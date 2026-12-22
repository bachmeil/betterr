# Using betterr with Dub

This page has been consolidated into [Setting Up a Project](setup.html),
which documents both supported workflows - Dub (recommended) and the
install.d script - along with the common requirements and gotchas
(linker flags for libR, `R_HOME` at runtime, R version).

Quick reference for the Dub workflow:

```
git clone <betterr repo url> /path/to/betterr
dub add-local /path/to/betterr     # once per machine
```

```sdl
# your project's dub.sdl
name "myproject"
targetType "executable"
dependency "betterr" version="*"
```

```
dub build
R_HOME=$(R RHOME) ./myproject
```

A complete, verified example lives in `examples/dub/` in the repo.
See [setup.html](setup.html) for the full documentation.
