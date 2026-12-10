memalloc_src               := memalloc/djprof_mod.f memalloc/dim_mod.f memalloc/modules.f memalloc/allocation.f 
cluster_gen_src            := $(wildcard cluster_gen/*.f)
common_sub_src             := $(wildcard common_sub/*.f)
renormalization_src        := $(wildcard renormalization/*.f)
phd_mi_noso_nosp_nosym_src := phd_mi_noso_nosp_nosym/ped_gpu_assembly_mod.f $(filter-out phd_mi_noso_nosp_nosym/lapack_axb.f phd_mi_noso_nosp_nosym/ped_gpu_assembly_mod.f, $(wildcard phd_mi_noso_nosp_nosym/*.f))

CUDA ?= 0
CUDA_BUILD = cpu
GPU_OBJECTS =
GPU_LINK_FLAGS =
ifeq ($(CUDA),1)
CUDA_BUILD = gpu
phd_mi_noso_nosp_nosym_src := $(filter-out phd_mi_noso_nosp_nosym/gpu_lu_stub.f, $(phd_mi_noso_nosp_nosym_src))
GPU_OBJECTS = $(BUILDDIR)/gpu/complex_lu.o $(BUILDDIR)/gpu/ped_assembly.o $(BUILDDIR)/gpu/ped_scatter.o
GPU_LINK_FLAGS = -lcusolver -lcudart -lcublas
GPU_CXX_LINK_FLAGS = -lstdc++
endif

SRCS   = $(memalloc_src) $(cluster_gen_src) $(common_sub_src) $(renormalization_src) $(phd_mi_noso_nosp_nosym_src)
MAIN_F = phd_mi_noso_nosp_nosym/main.f
SO     = _phd_mi_noso_nosp_nosym.so

include ../../../options.mk

$(BUILDDIR)/phd_mi_noso_nosp_nosym/gpu_lu_stub.o: $(BUILDDIR)/phd_mi_noso_nosp_nosym/ped_gpu_assembly_mod.o
$(BUILDDIR)/phd_mi_noso_nosp_nosym/axb_mat_ms_la.o: $(BUILDDIR)/phd_mi_noso_nosp_nosym/ped_gpu_assembly_mod.o
