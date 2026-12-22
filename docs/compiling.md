# Compilation

You need to make the betterr modules available for import, and you need to link to the R shared library (`libR.so` on Unix, `R.dll` on Windows). No helper packages (RInside or similar) are needed - betterr embeds R directly through the libR API.

Project setup (making the modules available for import) is documented in
[Setting Up a Project](setup.html), which covers both the Dub workflow
(recommended) and the install.d script. This page keeps the reference
material on finding the R shared libraries.

At runtime, set `R_HOME` so the embedded R can find its installation (on Windows, R.dll discovers R_HOME itself from the environment or Registry, so this is not needed there):

```
R_HOME=$(R RHOME) ./program
```

Installed R packages are found through R's usual library paths. betterr also adds the standard site/user library directories to `.libPaths()` at startup if they are missing, so packages installed in the site library are found without extra environment variables.

## Finding libR.so

`libR.so` lives in the `lib` subdirectory of R's home directory. To find R's home directory, run:

```
R RHOME
```

On my system this returns `/usr/lib/R`, so the linker directive is `-L/usr/lib/R/lib/libR.so`.

## Windows

On Windows, link against `R.dll`'s import library (provided by Rtools, usually as `libR.dll.a`), and make sure `R.dll` is on `PATH` at runtime (or load it from its full path). R.dll discovers `R_HOME` itself from the environment or the Registry. The Windows code path in betterr is best-effort and untested - see the project log for the checklist.

## Finding Matrix.so

If you're wanting to do low-level linear algebra operations for performance reasons (probably not the case), you'll need to link to Matrix.so. You can find its location by running this command in the terminal:

```
R -s -e 'cat(paste0(find.package("Matrix"), "/libs/Matrix.so\n"))'
```
