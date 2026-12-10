memalloc_src               := memalloc/djprof_mod.f memalloc/dim_mod.f memalloc/modules.f memalloc/allocation.f 
cluster_gen_src            := $(wildcard cluster_gen/*.f)
common_sub_src             := $(wildcard common_sub/*.f)
renormalization_src        := $(wildcard renormalization/*.f)
# omp_se_mod.f must compile before units that USE OMP_SE_MOD
# (findpaths*, pathop, phddif_se). pathfast.f (module PATHFAST_MOD) must
# precede edgedp.f, which USEs it. stage_mod.f is in common_sub (before these).
phd_se_noso_nosp_nosym_src := \
  phd_se_noso_nosp_nosym/omp_se_mod.f phd_se_noso_nosp_nosym/pathfast.f \
  $(sort $(filter-out phd_se_noso_nosp_nosym/omp_se_mod.f phd_se_noso_nosp_nosym/pathfast.f,$(wildcard phd_se_noso_nosp_nosym/*.f)))

CUDA ?= 0
GPU_OBJECTS =
GPU_LINK_FLAGS =
GPU_CXX_LINK_FLAGS =
ifeq ($(CUDA),1)
phd_se_noso_nosp_nosym_src := $(filter-out phd_se_noso_nosp_nosym/edgedp_gpu_stub.f,$(phd_se_noso_nosp_nosym_src))
GPU_OBJECTS = $(BUILDDIR)/gpu/edgedp_fact_gpu.o
GPU_LINK_FLAGS =
GPU_CXX_LINK_FLAGS = $(CUDA_LIBDIR)/libcudart.so -Wl,-rpath,$(CUDA_LIBDIR) -lstdc++
endif

SRCS   = $(memalloc_src) $(cluster_gen_src) $(common_sub_src) $(renormalization_src) $(phd_se_noso_nosp_nosym_src)
MAIN_F = phd_se_noso_nosp_nosym/main.f
SO     = _phd_se_noso_nosp_nosym.so

include ../../../options.mk

# R1-split (Sep 2026): gfortran-15 -fopenmp miscompiles some legacy units
# in this closure (heap smash at runtime; root-caused via isolation
# builds). OpenMP directives live ONLY in OMP_SRCS below; everything else
# builds without -fopenmp. The link keeps -lgomp (F2PYFLAGS) for the OMP
# runtime calls. TLS-touching objects are all inside OMP_SRCS (linker
# enforces: TLS/non-TLS mixing fails the link loudly, never silently).
OMP_SRCS := memalloc/modules.f common_sub/stage_mod.f \
  phd_se_noso_nosp_nosym/omp_se_mod.f phd_se_noso_nosp_nosym/findpaths1.f \
  phd_se_noso_nosp_nosym/findpaths2.f phd_se_noso_nosp_nosym/findpaths3.f \
  phd_se_noso_nosp_nosym/findpaths4.f phd_se_noso_nosp_nosym/findpaths5.f \
  phd_se_noso_nosp_nosym/matdif.f phd_se_noso_nosp_nosym/pathfast.f \
  phd_se_noso_nosp_nosym/pathop.f phd_se_noso_nosp_nosym/phddif_se.f \
  phd_se_noso_nosp_nosym/do_main.f common_sub/read_data.f common_sub/uj_sq.f \
  phd_se_noso_nosp_nosym/edgedp.f
OMP_OBJS := $(addprefix $(BUILDDIR)/,$(patsubst %.f,%.o,$(OMP_SRCS)))
$(OMP_OBJS): GFORTRAN_FFLAGS += -fopenmp
# edgedp.f has 11 code lines > 72 columns
$(BUILDDIR)/phd_se_noso_nosp_nosym/edgedp.o: GFORTRAN_FFLAGS += -ffixed-line-length-132
$(filter-out $(OMP_OBJS),$(OBJS)): GFORTRAN_FFLAGS := -O2 -ffast-math
