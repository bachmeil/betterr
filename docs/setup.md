# Setting Up a Project

There are two supported ways to use betterr from a D project:

1. **Dub** (recommended) - register a clone of the repo as a Dub package
   and add a dependency to your recipe. Nothing is copied into your
   project; you always compile against the clone.
2. **install.d** (no Dub) - a script that copies the betterr sources
   into your project directory so they compile with the D `-i` option.

Both ways link only against the R shared library (`libR.so` on Unix,
`R.dll` on Windows). No helper packages (RInside or similar) are needed -
betterr embeds R directly through the libR API. Requirements:

- R version 4.5 or later (for the external-pointer function API used by
  `betterr.dfunc`).
- A D compiler: both dmd and LDC work.
- Linux is the development platform. WSL works fine on Windows. Native
  Windows support exists but is untested - see the project log.

## Option 1: Dub

### 1. Register the clone (once per machine)

```
git clone <betterr repo url> /path/to/betterr
dub add-local /path/to/betterr
```

`dub add-local` registers the directory as the package `betterr`
(version `~master`). Alternatively, `dub add-path /path/to` registers a
search path (useful if you keep several package clones under one
directory).

The Dub package covers the core modules (`betterr/`) plus `dstats/`.
The generated wrapper trees (`base/`, `cran/`), the ImportC helpers
(`gsl/`, `gretl/`), and `mir/` are not part of the Dub package - use the
install.d workflow below, or add them to your own recipe, if you need
them.

### 2. Depend on it from your project

`dub.sdl`:

```sdl
name "myproject"
targetType "executable"
dependency "betterr" version="*"
```

or `dub.json`:

```json
{
  "name": "myproject",
  "targetType": "executable",
  "dependencies": { "betterr": "*" }
}
```

### 3. Write D code that uses R

```d
import betterr.r, betterr.rcall, betterr.vector;
import std.stdio;

void main() {
  startR();                                   // embed R
  auto v = Vector([1.0, 2.0, 3.0, 4.0]);
  auto m = callR("mean", arg("x", v));       // call any R function
  writeln("mean = ", m.as!double);
  closeR();
}
```

A complete, verified example lives in `examples/dub/` (app.d + dub.sdl)
in the repo.

### 4. Build and run

```
dub build
R_HOME=$(R RHOME) ./myproject
```

## Option 2: install.d (no Dub)

### 1. Copy the sources into your project

From the repo clone:

```
rdmd ./install.d /path/to/myproject [mainfile.d]
```

This copies the core modules into `/path/to/myproject/betterr/`, plus
`dstats/`, `gsl/`, `gretl/`, and a Makefile. Unlike the Dub package, the
full source tree is available, including the generated wrapper trees
(`base/`, `cran/`) if you copy those too. The optional second argument
names your main source file (default `file.d`).

### 2. Compile and run

```
cd /path/to/myproject
ldmd2 -i mainfile.d -L$(R RHOME)/lib/libR.so -of=myproject
R_HOME=$(R RHOME) ./myproject
```

or simply `make`, which uses the generated Makefile (it locates libR
through `R RHOME` and links only libR).

To refresh an existing installation after updating the clone, run
`rdmd ./update.d /path/to/myproject` from the clone.

## Common gotchas (both workflows)

- **Finding libR at link time.** `libR.so` lives in the `lib`
  subdirectory of R's home directory; run `R RHOME` to find it. With
  Dub, betterr's recipe adds `-lR` via `lflags`. If libR is not in your
  linker's default search path, provide the directory - with LDC/dmd
  the flag needs a doubled `-L`:

  ```
  DFLAGS="-L-L$(R RHOME)/lib" dub build
  ```

  With `-i` compilation, pass the full path to the shared library:
  `-L$(R RHOME)/lib/libR.so`.
- **Do not use `"libs": ["R"]` in a Dub recipe.** dub resolves that
  through pkg-config, and R's `libR.pc` carries build flags
  (`-fopenmp`, `--export-dynamic`) that break the link. This is why
  betterr's own recipe uses `lflags` instead.
- **Runtime: set `R_HOME` on Unix** (`R_HOME=$(R RHOME) ./myproject`);
  without it `startR()` throws a clear exception. On Windows, R.dll
  discovers `R_HOME` itself from the environment or Registry.
- **Installed R packages** are found through R's usual library paths.
  betterr also adds the standard site/user library directories to
  `.libPaths()` at startup if they are missing, so packages installed
  in the site library are found without extra environment variables.
- **Always call `startR()` at the start of your program and `closeR()`
  at the end.** If you get segfaults for no obvious reason, the first
  thing to check is that you called `startR`.

## Windows

On Windows, link against `R.dll`'s import library (provided by Rtools,
usually `libR.dll.a`), and make sure `R.dll` is on `PATH` at runtime.
The Windows code path in betterr is best-effort and untested - see the
project log for the checklist.
