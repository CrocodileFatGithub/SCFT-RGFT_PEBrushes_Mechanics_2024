OBJ=PB.o
PB:$(OBJ)
	cc -O2 $(OBJ) -o PB -lm -L/share/apps/software/fftw-3.3.8/lib -lfftw3
PB.o:PB.c
	cc -O -c PB.c


