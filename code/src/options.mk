PYTHON   = python
PYMAJ    = 3
PYMIN    = 5

FC       = gfortran
F2PY     = $(PYTHON_EXE) -m numpy.f2py --f77exec=$(FC) --f90exec=$(FC)

NO_VENV  = 0
DEBUG    = 0
VERBOSE  = 0
BUILDDIR = ./build
INSTALL_PREFIX = $(HOME)/.local
NATIVE ?= 0


################################################################################
# GFORTRAN CONFIGURATION                                                       #
################################################################################
# NOTE: -march=native makes this build machine-specific. For a portable
# binary use: GFORTRAN_FFLAGS = -O3 -ffast-math -fopenmp
GFORTRAN_FFLAGS      = -O3 -march=native -ffast-math -fopenmp
GFORTRAN_FFLAGS_DBG  = -g -Wall -Wextra -Warray-temporaries -Wconversion 
GFORTRAN_FFLAGS_DBG += -fbacktrace -ffree-line-length-0 -fcheck=all
GFORTRAN_FFLAGS_DBG += -ffpe-trap=zero,overflow,underflow -finit-real=nan

# Optional workstation build profile for the measured CPU/GPU assembly path.
# Keep the default portable; NATIVE=1 enables host-specific optimization.
ifeq ($(NATIVE),1)
ifeq ($(FC),gfortran)
ifeq ($(DEBUG),1)
$(error NATIVE=1 is only supported for release builds (DEBUG=0))
endif
else
$(error NATIVE=1 currently requires gfortran)
endif
endif
################################################################################

################################################################################
# IFORT CONFIGURATION                                                          #
################################################################################
IFORT_FFLAGS     = 
IFORT_FFLAGS_DBG =
################################################################################

################################################################################
# F2PY CONFIGURATION                                                           #
################################################################################
F2PYFLAGS     = --opt=-O2 -llapack -lblas -lgomp
F2PYFLAGS_DBG = --debug-capi --debug
################################################################################



################################################################################
# /!\ DO NOT EDIT BELOW THAT LINE (unlesss you know what you're doing...)      #
# CORE CONFIGURATION                                                           #
################################################################################
VERSION:=$(shell git describe 2>/dev/null | sed 's/-\([0-9]\+\)-.*/.dev\1/g')
ifeq ($(strip $(VERSION)),)
  VERSION:=$(shell cat $(dir $(lastword $(MAKEFILE_LIST)))msspec/VERSION 2>/dev/null)
endif
ifeq ($(strip $(VERSION)),)
  VERSION:=4.2.0.post1
endif
VENV_PATH := $(INSTALL_PREFIX)/src/msspec_venv_$(VERSION)


# Checking Python path and version
PYTHON_EXE := $(shell command -v $(PYTHON) 2> /dev/null)

ifndef PYTHON_EXE
  $(error Unable to find the $(PYTHON) executable!)
endif

ifeq ($(shell $(PYTHON_EXE) -c "import sys; exit(sys.version_info >= ($(PYMAJ),$(PYMIN)))"; echo $$?),0)
   $(error Python version >= $(PYMAJ).$(PYMIN) is needed!)
endif

# Checking your distribution type and release
LSB_RELEASE := $(shell command -v lsb_release 2> /dev/null)
DISTRO_RELEASE =

ifdef LSB_RELEASE
  DISTRO_RELEASE = $(shell echo $(shell $(LSB_RELEASE) -s -i)-$(shell $(LSB_RELEASE) -s -r) | tr [:upper:] [:lower:] )
endif

ifndef DISTRO_RELEASE
  $(warning Unable to guess your OS name and version)
endif

# Define the INSIDE_VENV variable
ifeq ($(NO_VENV), 1)
  INSIDE_VENV =
else
  INSIDE_VENV = . $(VENV_PATH)/bin/activate && 
endif




ifeq ($(VERBOSE),0)
  OUPUT_REDIRECTION := 1>/dev/null 2>/dev/null
  MAKEFLAGS = -s --no-print-directory
else
  OUPUT_REDIRECTION:=
  MAKEFLAGS += --debug=b
endif

PREFIX=
SUFFIX=

ifeq ($(FC),gfortran)
  PREFIX = GFORTRAN
endif

ifeq ($(FC),IFORT)
  PREFIX = IFORT
endif

ifeq ($(DEBUG),1)
  SUFFIX = _DBG
endif

FFLAGS = $($(PREFIX)_FFLAGS$(SUFFIX))

OBJS = $(addprefix $(BUILDDIR)/, $(patsubst %.f,%.o, $(filter-out $(MAIN_F), $(SRCS))))

.PHONY: clean obj all info

help:


info:
	@echo "Compilation information for msspec $(VERSION)"
	@echo "FC    : $(FC)"
	@echo "FFLAGS:"
	@for flag in $(FFLAGS); do echo "\t$$flag"; done


all: $(SO)


obj: $(OBJS)


clean::
	@if test -d $(abspath $(BUILDDIR)); then \
	    echo "Removing $(abspath $(BUILDDIR))..."; \
	    rm -r $(abspath $(BUILDDIR)); \
	 fi
	@if test x$(SO) != x; then \
           if test -f $(SO); then \
             echo "Removing $(SO)..."; rm $(SO); \
           fi; \
         fi


$(BUILDDIR)/%.o: %.f
	@echo "Compiling $@..."
	mkdir -p $(basename $@)
	$(FC) $(FFLAGS) -J $(BUILDDIR) -I $(BUILDDIR) -fPIC -o $@ -c $^ $(OUPUT_REDIRECTION)

SO_BUILD ?= $(SO)
ifneq ($(CUDA_BUILD),)
SO_BUILD = $(BUILDDIR)/msspec_mode_$(CUDA_BUILD)/$(SO)
endif

NVCC        ?= /usr/local/cuda/bin/nvcc
NVCC_CCBIN  ?= g++-13
CUDA_ARCH   ?= sm_86
CUDA_LIBDIR ?= /usr/local/cuda/lib64

$(BUILDDIR)/gpu/complex_lu.o: ../../../../../gpu/complex_lu.cu
	mkdir -p $(dir $@)
	nvcc -std=c++17 -O2 -Xcompiler=-fPIC,-fno-exceptions,-fno-rtti,-fno-unwind-tables,-fno-asynchronous-unwind-tables -c $< -o $@

$(BUILDDIR)/gpu/ped_assembly.o: ../../../../../gpu/ped_assembly.cu
	mkdir -p $(dir $@)
	nvcc -std=c++17 -O2 -Xcompiler=-fPIC,-fno-rtti -c $< -o $@

$(BUILDDIR)/gpu/ped_scatter.o: ../../../../../gpu/ped_scatter.cu
	mkdir -p $(dir $@)
	nvcc -std=c++17 -O2 -Xcompiler=-fPIC,-fno-exceptions,-fno-rtti,-fno-unwind-tables,-fno-asynchronous-unwind-tables -c $< -o $@

$(BUILDDIR)/gpu/edgedp_fact_gpu.o: gpu/edgedp_fact_gpu.cu
	mkdir -p $(dir $@)
	$(NVCC) -ccbin $(NVCC_CCBIN) -std=c++17 -O3 -arch=$(CUDA_ARCH) -Xcompiler=-fPIC -c $< -o $@

$(SO_BUILD): $(OBJS) $(MAIN_F) $(GPU_OBJECTS)
	@echo "building Python binding $@..."
	mkdir -p $(dir $@)
	LDFLAGS="$(LDFLAGS) $(GPU_CXX_LINK_FLAGS)" $(F2PY) $(F2PYFLAGS) $(GPU_LINK_FLAGS) -I$(abspath $(BUILDDIR)) -m $(basename $(SO)) -c $(abspath $(OBJS)) $(abspath $(GPU_OBJECTS)) $(abspath $(MAIN_F)) $(OUPUT_REDIRECTION)
	mv $(basename $(SO)).*.so $@

ifneq ($(SO_BUILD),$(SO))
.PHONY: FORCE_MODE_LINK
$(SO): $(SO_BUILD) FORCE_MODE_LINK
	ln -sf $(SO_BUILD) $@
endif
