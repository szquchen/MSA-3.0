# using ifort and MKL
FC = ifx
######## sequential ########
FLAGS = -O -qmkl=sequential
######## parallel with openmp ########
#FLAGS = -r8 -O -qopenmp -qmkl=parallel

%.o: %.f90
	$(FC) $(FLAGS) -c $<

OBJPES := basis41_495.o  pes_shell.o
OBJOPT := opt.o  xopt.o
OBJNMA := nma_proc.o  nma.o

xopt.x : $(OBJPES) $(OBJOPT)
	$(FC) $(FLAGS) -o $@ $^

nma.x  : $(OBJPES) $(OBJNMA)
	$(FC) $(FLAGS) -o $@ $^

clean:
	rm -f *.o *.mod *.x	
