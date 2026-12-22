# Dub example: using betterr from a D project

This directory is a minimal Dub consumer project for betterr. It was
verified end-to-end (build + run) with dub 1.43 and both dmd and LDC
(ldmd2) on Ubuntu.

## Setup (once per machine)

Register the betterr repo clone with Dub so your projects can depend on
it by name:

```
dub add-local /path/to/betterr
```

(`dub add-path /path/to` also works if the clone's parent directory
should be searched for packages.)

## Build and run

```
cd examples/dub
dub build
R_HOME=$(R RHOME) ./betterr-example
```

Expected output: `mean of 1:4 = 2.5`

Notes:

- `dub build` works out of the box on machines where `libR.so` is in the
  linker's default search path (this machine has `/usr/lib/libR.so ->
  R/lib/libR.so`). On a fresh machine, tell the linker where libR lives:

  ```
  DFLAGS="-L-L$(R RHOME)/lib" dub build     # note the double -L for LDC/dmd
  ```

  or add the path to your own recipe: `lflags "-L/usr/lib/R/lib"`.
- `R_HOME` must be set at runtime on Unix (R.dll discovers it itself on
  Windows). Without it, startR() throws a clear exception.
- Both dmd and LDC work: `dub build --compiler=ldmd2`.
- Do NOT put `"libs": ["R"]` in a recipe: dub 1.43 resolves that through
  pkg-config, and R's libR.pc carries build flags (-fopenmp etc.) that
  break the link. betterr's dub.json therefore uses `lflags: ["-lR"]`.

See docs/dub.md for the full guide, including the install.d alternative
that needs no Dub at all.
