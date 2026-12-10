
#SRCS   = phagen_scf_2.1_dp.f
SRCS   = phagen_scf.f
MAIN_F = main.f
SO     = libphagen.so

include ../../../options.mk

# PHAGEN is serial: -fopenmp would move its large local arrays to the stack
FFLAGS := $(filter-out -fopenmp,$(FFLAGS))
