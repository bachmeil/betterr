REPO=~/repos/betterr
# betterr links directly against the R shared library (no RInside).
LINK=-L/usr/lib/R/lib/libR.so
MATRIX=-L/usr/lib/R/library/Matrix/libs/Matrix.so
QUADPROG=-L/usr/local/lib/R/site-library/quadprog/libs/quadprog.so

dep:
	mkdir -p betterr
	cp $(REPO)/betterr/*.d $(shell pwd)/betterr

cblas:
	cp $(REPO)/cblas $(shell pwd)/cblas

cran:
	cp $(REPO)/cran $(shell pwd)/cran

mir:
	cp $(REPO)/mir $(shell pwd)/mir
