# Build the Fortran programs:  make -C rumbl/fortran
# Binaries go in bin/.  rumbl runs this in a temporary copy of the sources
# and keeps the programs in ~/.cache/rumbl (see rumbl/build.py).
# rst1pass and asdf2fits are built without optimization, as Jay's own
# build scripts do; xym2mat and xym2bar with -O2.
FC      = gfortran
FFLAGS  = -O2
LZ4     = asdf_uncompress_lz4_f90.f90 asdf_uncompress_lz4_c.c

all: bin/rst1pass bin/asdf2fits bin/xym2mat bin/xym2bar

bin/rst1pass: rst1pass.F readasdf_r4.f $(LZ4) | bin
	cd bin && $(FC) -J. ../rst1pass.F ../readasdf_r4.f $(addprefix ../,$(LZ4)) -o rst1pass

bin/asdf2fits: asdf2fits.F $(LZ4) | bin
	cd bin && $(FC) -J. ../asdf2fits.F $(addprefix ../,$(LZ4)) -o asdf2fits

bin/xym2mat: xym2mat.F | bin
	$(FC) $(FFLAGS) xym2mat.F -o $@

bin/xym2bar: xym2bar.F | bin
	$(FC) $(FFLAGS) xym2bar.F -o $@

bin:
	mkdir -p bin

clean:
	rm -rf bin

.PHONY: all clean
