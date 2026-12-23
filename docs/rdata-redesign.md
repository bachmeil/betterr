# RData Redesign: Preserve-Based Handles with Automated Cleanup

Design note for the migration of `betterr/rdata.d` from name-based
lifetime management to preserve-based handles. Status: **all steps
(1-5) complete** (see the project log, sections 10-16). The legacy
name-binding path described below (.name, genRName, update(), the
.data compat property) has been **deleted**; the sections that
describe it are kept as history. RData now holds objects exclusively
via the preserve list, with `.x` and `.isSet` as the supported
accessors, and all R calls go through `callR` (betterr.rcall).

## Why the current design has to go

The current `RData` manages an R object's lifetime through a **generated
variable name in R's global environment**: construction binds the object
to `x<timestamp><counter>` (via `defineVar` or by evaluating
`name <- code; name`), and the destructor cleans up by parsing and
evaluating `rm(name)`. Problems, in order of severity:

1. **Broken copy semantics.** The hand-rolled refcount has real bugs:
   the `this(RData rd)` copy constructor reads the *new* storage's
   uninitialized `refcount` instead of the source's, allocates fresh
   storage instead of sharing, and never builds the release string, so
   the destructor of anything copied that way sends uninitialized bytes
   to R. `free()` nulls only one copy's pointer, leaving other copies
   dangling.
2. **The destructor calls into R unconditionally** - no guard for "R is
   already closed" (a global `RData` destroyed after `closeR()` calls
   into a dead R) or for the calling thread.
3. **Every construction and destruction parses and evaluates R code**,
   and `genRName` allocates (clock + format) per object. The global
   environment fills with `x...` variables visible in `ls()`, which can
   collide with user variables.
4. **`as(T)` is a hardcoded static-if chain** - it does not work with
   any type; every new wrapper type requires editing `rdata.d`.
5. `r.d` also contains an abandoned `ProtectedRObject` experiment
   (hand-rolled refcount + pointer-based unprotect, unsafe because R's
   protect stack is strictly LIFO). The redesign replaces both.

## The new design

Two ideas, both standard practice for embedding applications:

### 1. Hold objects with R's preserve list, not with names

`R_PreserveObject` / `R_ReleaseObject` (Rinternals.h) are exactly the
mechanism R provides for holding objects across calls: order-independent
(unlike the protect stack), no names, no parsing, direct C calls.
`rcall.d` already uses `R_PreserveObject` for its closure cache; the
redesign uses it for all objects.

- Construction: `Rf_protect(x); R_PreserveObject(x); Rf_unprotect(1);`
  (protect first - `R_PreserveObject` itself conses onto the precious
  list and can allocate, so the object must be protected across it).
- Destruction: `R_ReleaseObject(x)` - one C call, no allocation.
- Legacy names, when needed, are bound **on demand** (first `.name`
  access) and unbound with `R_removeVarFromFrame(sym, R_GlobalEnv)` -
  also a public C API (Rinternals.h), so no `rm()` evaluation and no
  fixed-size release buffer is needed anywhere.

### 2. Automate the refcounting with `SafeRefCounted`

`std.typecons.SafeRefCounted` (Phobos; the direction the project index
already points to) replaces the hand-rolled `refcount` / postblit /
destructor trio. It mallocs the store, increments on copy, and calls
`destroy` on the payload - running the payload's destructor - when the
last reference dies. The copy bugs disappear by construction.

```d
struct RData {
  private static struct Payload {
    Robj x = null;
    Robj sym = null;    // installed symbol, only if a name was bound
    string name;        // bound name, empty until first .name access
    ~this() {
      if (x !is null && rActive) {
        if (sym !is null) R_removeVarFromFrame(sym, R_GlobalEnv);
        R_ReleaseObject(x);
      }
    }
  }
  private SafeRefCounted!Payload payload;
  // public API: x (read-only), name (on-demand binding), update(),
  // reset(Robj), as(T), apply(), classInfo(), print(), free()
}
```

The payload destructor checks `rActive` (exposed from `r.d`'s existing
`rStarted` flag, set by `startR`/`closeR`) before calling into R, so
destruction after `closeR()` is a no-op instead of a crash.

### "Works with any type": generic `as(T)`

```d
T as(T)() {
  static if (is(T == string))            return x.scalar!string;
  else static if (is(T == bool))         return x.scalar!int.to!bool;
  else static if (is(T == double) || is(T == int) ||
                  is(T == long) || is(T == ulong))
                                         return x.scalar!T;
  else static if (is(typeof(T(this))))   return T(this);
  else static assert(false, "RData.as: no conversion to " ~ T.stringof);
}
```

Any present *or future* wrapper type works with zero edits to `rdata.d`,
provided it has a `this(RData)` constructor. (The scalar branch is
limited to the types `r.d`'s `scalar` template actually supports.)

### Efficiency

| Operation | Before | After |
|---|---|---|
| Construct from `Robj` | clock+format allocs, `defineVar`, protect/unprotect | protect + preserve + unprotect (3 C calls) |
| Destroy last reference | parse + eval `rm(name)` in R | `R_ReleaseObject` (+ `R_removeVarFromFrame` if named) |
| `Vector(rd)` (step 3) | re-evaluates `name[]` in R, new global binding per copy | share payload + `Rf_length` + `REAL` |
| R workspace | polluted with `x...` vars | clean unless `.name` is used |

## Compatibility contract (step 2)

Step 2 keeps the public API working so no legacy call site changes:

- `RData(string code)` - evaluates the code, preserves the result. No
  name is bound until `.name` is first accessed.
- `RData(Robj x, string name)` - preserves `x` and binds `name`
  immediately (used by `rcall.d`, `dfunc.d`, and the test suites).
- `.name` - on first access, binds the object to a fresh `genRName()`
  name in `R_GlobalEnv` and remembers it; subsequent accesses return the
  same name. Every existing pattern (`evalR(fn ~ "(" ~ v.name ~ ")")`)
  keeps working because the name string comes from `.name` itself, so
  the binding always exists before the code that uses it is evaluated.
- `.x` becomes **read-only**; the two assignment sites
  (`array.d:178`, `matrix.d:28`) are converted to `update()` /
  `reset(Robj)`, which do proper preserve/release bookkeeping.
- `update()` re-reads the object by name and swaps it in with correct
  bookkeeping (preserve new, rebind, release old) - required by
  `list.d`'s `opIndexAssign`, which modifies the object in R and then
  calls `update()`.
- `free()` releases immediately and nulls the payload (same
  "you know what you're doing" contract as before).
- `genRName()` stays (the test suites call it directly).

Known casualty: `cran/matrix.d` constructed `RDataStorage` directly and
poked `refcount`/`name`/`x`; its two constructors are rewritten to the
public API (`RData(evalR(...))` with the class assignment done inside a
`local({...})` block).

## Migration plan

1. **r.d**: declare `R_ReleaseObject`, `R_removeVarFromFrame`; expose
   `rActive()`. *(done)*
2. **rdata.d**: rewrite as above; fix `array.d`, `matrix.d`,
   `cran/matrix.d` call sites. *(done)*
3. **Wrappers become views**: `Vector`/`Matrix`/`List`/`DataFrame`
   constructors from `RData` share the payload instead of re-evaluating
   `name[]`.
4. **Name-free call sites**: convert the `baser.d` mixins and other
   name-interpolating code to `callR` (which passes args as direct
   SEXPs through a LANGSXP built with the C API).
5. **Delete the legacy path**: `genRName`, the on-demand name binding,
   and `ProtectedRObject` in `r.d`.

Each step is verified against the existing suites: `testrcall`,
`testdfunc`, `testnewvars`, `testgenbase`, `testpkgdata`, `testbase`,
plus `testcran`/`testpair` for the `cran/matrix.d` rewrite.

## Tradeoffs

- `R_ReleaseObject` walks R's preserved list (O(n) in live preserved
  objects). Fine for typical n; if profiling ever shows otherwise, the
  fallback is an object table in a *private* environment (hash-based,
  still no global pollution, still no parsing).
- Code that deliberately uses the R-side name (interactive inspection)
  keeps working via on-demand binding until step 5 removes it; a debug
  tool can retain it after that.
- `SafeRefCounted` without `-preview=dip1000` is `@system` - fine for
  this codebase, which is not `@safe`.
- The endgame alternative is unique ownership (disabled postblit,
  move-only) - simplest and fastest, but a big breaking change since
  the codebase copies `RData` constantly. Deferred.
