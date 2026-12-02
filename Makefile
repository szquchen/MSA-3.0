# Override any setting on the make command line, e.g. make FC=gfortran.
SYSTEM ?= $(shell uname -s)

# GNU Make defines FC=f77 by default; replace only that built-in or unset value.
ifneq ($(filter default undefined,$(origin FC)),)
ifeq ($(SYSTEM),Darwin)
FC := gfortran
else
FC := $(shell if command -v ifx >/dev/null 2>&1; then echo ifx; \
              elif command -v ifort >/dev/null 2>&1; then echo ifort; \
              else echo gfortran; fi)
endif
endif

FLAGS ?= -O2
ifeq ($(SYSTEM),Darwin)
# Apple silicon (and Intel macOS): system BLAS/LAPACK framework.
LAPACK_LIBS ?= -framework Accelerate
else
ifneq ($(filter ifx ifort,$(notdir $(firstword $(FC)))),)
LAPACK_LIBS ?= -mkl=sequential
else
# GNU Fortran requires MKL's GNU LP64 interface, with 32-bit LAPACK integers.
# Support both older lib/intel64 and newer lib layouts beneath MKLROOT.
MKL_LIBDIR ?= $(if $(wildcard $(MKLROOT)/lib/intel64/libmkl_gf_lp64.*),$(MKLROOT)/lib/intel64,$(if $(MKLROOT),$(MKLROOT)/lib))
comma := ,
MKL_SEARCH = $(if $(strip $(MKL_LIBDIR)),-L$(MKL_LIBDIR) -Wl$(comma)-rpath$(comma)$(MKL_LIBDIR))
LAPACK_LIBS ?= $(MKL_SEARCH) -Wl,--no-as-needed -lmkl_gf_lp64 -lmkl_sequential -lmkl_core -lpthread -lm -ldl
endif
endif
SUFFIX ?= 41_5
# Basis source basename; the driver supplies the actual retained PIP count.
BASIS ?= basis41_208

.PHONY: all clean
all: fit.x test.x

%.o: %.f90
	$(FC) $(FLAGS) -c $<

OBJGET := $(BASIS).o  pes_shell.o  test.o
OBJFIT := $(BASIS).o  fit$(SUFFIX).o

test.x : $(OBJGET)
	$(FC) $(FLAGS) -o $@ $^

fit.x  : $(OBJFIT)
	$(FC) $(FLAGS) -o $@ $^ $(LAPACK_LIBS)

pes_shell.o: $(BASIS).o
test.o: pes_shell.o
fit$(SUFFIX).o: $(BASIS).o

clean:
	rm -f *.o *.mod *.x	
