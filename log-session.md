# Session Change Log

Log of all changes made in this working copy (`/home/office/prog/betterrdev`)
so they can be moved back into the main repo. Two work items are covered:
native D versions of base R math functions, and a generic R call mechanism
("Phase 1") giving access to all installed packages.

Files changed or added:

```
betterr/baser.d        modified   (native abs/sqrt/ceiling/floor/trunc/round/signif)
betterr/r.d            modified   (new R API declarations)
betterr/rdata.d        modified   (genRName, buildRelease, new RData(Robj, name) ctor)
betterr/rcall.d        NEW        (generic callR/arg/rawCode mechanism)
betterr/everything.d   modified   (public import betterr.rcall)
testing/testrcall.d    NEW        (test suite for rcall)
testing/Makefile       modified   (added "rcall" target)
```

---

## 1. Native D versions of base R functions (betterr/baser.d)

### What changed

The seven mixin lines

```d
mixin(function0("abs"));
mixin(function0("sqrt"));
mixin(function0("ceiling"));
mixin(function0("floor"));
mixin(function0("trunc"));
mixin(function4("round", "round", "digits = 0"));
mixin(function4("signif", "signif", "digits = 6"));
```

were replaced (at the same location in the file) by a native implementation
section. The mixin generator functions `function0`..`function7` are untouched
and still used by the remaining mixins. All old function signatures are
preserved, so existing callers compile unchanged.

### Design

- Scalar overloads call `std.math` / `core.stdc.math` directly.
- `Vector` and `double[]` overloads loop over elements in D via a
  `mapNative(alias f)` template (alias parameter so calls inline and
  vectorize; a function-pointer parameter measurably blocked this) and
  allocate only the result vector on the R side.
- `round`/`signif` are line-by-line ports of R's compiled routines:
  - `froundR`  <- `src/nmath/fround.c` (round-half-to-even)
  - `fprecR`   <- `src/nmath/fprec.c`
  - `rPowDi`   <- `R_pow_di` in `src/main/arithmetic.c`
  - `asIntegerR` <- `IntegerFromReal` in `src/main/coerce.c` (what
    `Rf_asInteger` does with a double)
  - NA/NaN dispatch follows `math1`/`math2` in `src/main/arithmetic.c`.
- C library functions inside the ports (`log10`, `logb`, `nearbyint`,
  `floor`, `ceil`, `round`) are called through `core.stdc.math` because
  `std.math.log10` is a pure-D implementation that can differ by 1 ulp
  from the libm R uses. `sqrt` also uses `core.stdc.math.sqrt` so the
  NaN bit pattern for negative inputs matches R's.
- R's `NA_real_` (NaN with low 32 bits = 1954) is detected (`isNA`) and
  preserved, so `is.na()`/`is.nan()` in R distinguish results exactly as
  before. `abs` follows R's `do_abs` (plain `fabs` loop, no NaN restore);
  `sqrt`/`ceiling`/`floor`/`trunc` follow `math1` (incoming NaN kept
  when the result is NaN); `round`/`signif` follow `math2` (NA in -> NA,
  other NaN -> `R_NaN`).
- New typed overloads added: `round(x, int digits)` and
  `signif(x, int digits)` for `double`, `Vector`, `double[]`. The old
  string-option overloads (`round(x, "digits=3")`, defaults
  `"digits = 0"` / `"digits = 6"`) are kept: they parse the digits
  argument (`parseDigits`) and compute natively, falling back to the old
  `evalR` path only for option strings they don't understand.

### Behavior deliberately preserved (quirks)

- The `int`/`long` overloads reproduce the old `Rf_asInteger` coercion:
  truncation toward zero, `int.min` (NA_INTEGER) for NaN or out-of-int32
  results. This keeps `sqrt(5) == 2` and long results outside int32
  range yielding `int.min`.
- R's "NaNs produced" warning (e.g. `sqrt(-1)`) is not issued.

### Verification

- `testing/testbase.d` output is byte-identical to the output of the
  original mixin code (baseline captured before the change).
- A differential test (8,334 checks: ~50 edge-case values x 23 digit
  settings x all overload paths, including NA/NaN/Inf/subnormals,
  compared bit-for-bit against R) passed with 0 failures. Test script
  was kept outside the repo (`/tmp/dtest/testnative.d`).
- Performance vs the old evalR path: scalar `round` ~50-800x faster
  (depending on -O flags), `round(Vector)` ~1.7x faster at -O3,
  `abs(double[])` ~1.5x faster; huge-vector `abs` near parity (R's
  compiled C loop was already fast there). Remaining per-call cost is
  the result allocation, which still goes through `evalR("double(n)")`
  in `Vector`'s constructor.

---

## 2. Generic R call mechanism, "Phase 1" (betterr/rcall.d)

Gives access to every installed R package from D without per-function
wrappers:

```d
import betterr.rcall;
auto m = callR("stats::median", arg("x", v));
auto p = callR("paste", arg("a", "hello"), arg("b", "world"), arg("sep", "-"));
auto fit = callR("lm", arg("formula", rawCode("y ~ x")), arg("data", df));
```

### betterr/rcall.d (new module)

- `callR(string fn, NamedArg[] args...)` -> `RData`. Arguments are
  passed BY NAME; omitted arguments are left out of the call so R
  applies its own defaults (this is what guarantees identical arguments
  and defaults, including expression defaults and `missing()`).
- `arg(name, value)` accepts: `RData` and everything aliasing to it
  (`Vector`, `Matrix`, `List`, `DataFrame`, `IntVector`, `BoolVector`,
  `StringVector`), `Robj`, `double`/`float`, `int` (-> R integer),
  `long` (-> R double; R has no int64), `bool` (-> R logical),
  `string` (-> R character vector), `RawCode`.
- `rawCode(string)` marks raw R code, evaluated safely in R's global
  environment when the call is built (for formulas, functions, etc.).
- Calls are built as R language objects through the C API
  (`Rf_allocSExp(LANGSXP)` + `Rf_cons`/`SETCAR`/`SETCDR`/`SET_TAG`) and
  evaluated with `R_tryEval` in `R_GlobalEnv`. Nothing user-controlled
  goes through `evalR`: `evalInR` throws a C++ exception on R error,
  which aborts the process (verified empirically). R errors therefore
  become catchable D `Exception`s carrying R's message
  (`R_curErrorBuf`). Note: R still prints caught error messages to
  stderr; this is documented in the module header.
- Function resolution: `pkg::fn` via a call to `base::\`::\`` (loads the
  namespace on demand), bare names via `base::get` from the global
  environment. Both go through `R_tryEval`. Bootstrap functions
  (`base::get`, `base::\`::\``, `base::parse`, `base::eval`) are
  resolved once via `evalR` with constant, cannot-fail strings.
  Resolved closures are cached in an AA and kept alive with
  `R_PreserveObject`.
- Protection discipline: every freshly allocated SEXP is protected from
  creation until the call has been evaluated; `scope(exit)` guards
  balance the protect stack on error paths. Where LIFO pop order would
  pop the wrong object, the code pops all and re-protects the survivor
  (no R allocation in between). A 100k-call stress loop plus `gc()`
  confirmed the stack stays balanced.
- `SumType.match` handler order is load-bearing: match maps each case
  to the FIRST handler that can accept it, and `bool` converts
  implicitly to `int` while `int`/`long`/`bool` convert implicitly to
  `double`. Handlers must run most-specific first (`Robj, bool, int,
  long, string, RawCode, double`) or some become unreachable (compile
  error).
- Results are wrapped with the new `RData(Robj, name)` constructor, so
  they work with the rest of betterr and are `rm`'d by the destructor.

### betterr/rdata.d (modified)

- New module-level `genRName()`: 23-character names, "x" + 15 chars of
  timestamp to the second + 7-digit counter. The counter guarantees
  uniqueness when many variables are created within one second (pure
  microsecond timestamps could collide now that calls no longer pay an
  eval each). Both constructors use it.
- New constructor `this(Robj x, string name)`: binds `x` to `name` in
  R's global environment via `Rf_defineVar` (overwriting any existing
  binding), self-protecting during the bind. No R code is parsed.
- The string constructor was refactored to use `genRName()` and a new
  private `buildRelease()` helper (generalized from the hardcoded
  indices; identical output for 23-char names). Added `std.utf` import.

### betterr/r.d (modified)

Added to the existing `extern (C)` block (all confirmed exported by
libR.so): `Rf_allocSExp`, `SET_TAG`, `R_tryEval`, `R_PreserveObject`,
`Rf_isFunction`, `R_curErrorBuf`.

### betterr/everything.d (modified)

Added `betterr.rcall` to the public imports.

### testing/testrcall.d (new) + testing/Makefile (rcall target)

33 checks, all passing: basic calls vs the evalR path, defaults omitted
vs explicit (`na.rm`), namespace-qualified calls, argument type mapping
via `typeof()`, strings with quotes/backticks/`$` intact, `rawCode`
arguments (incl. `lm` with a formula), `Robj` passthrough, seven error
scenarios all throwing catchable exceptions (R error inside function,
unknown package, unknown function, non-function name, unused argument,
rawCode parse error, rawCode evaluation error) with the process
surviving, result integration (`Vector(rd)`, `as!double`, name bound in
R), 5000 rapid calls with zero name collisions and correct values, a
CRAN differential test (`quadprog::solve.QP` vs the evalR string path,
solution (0.5, 0.5)), and a 100k-call stress loop + `gc()`.

---

## Regression status

- `testing/testbase.d` (built with `-version=mir`) output is
  byte-identical to the baseline captured before ANY changes this
  session, covering both work items together.
- `testing/testvector.d`, `testmatrix.d`, `testlist.d`,
  `testdataframe.d` all still compile after the `rdata.d` changes;
  their executables were not run (an approval timeout stopped that
  batch) - worth a manual run in the main repo.
- Pre-existing issue noticed but NOT fixed (identical before and after
  our changes): `fastQuantile` in `baser.d` (non-mir branch) misuses
  `partialSort` (needs `upper+1`, not `upper`) and asserts/crashes on
  `p = 0`.

## Environment notes for building/running in the main repo

- The system RInside (`/usr/lib/R/site-library/RInside`) fails at
  runtime here ("function 'Rcpp_precious_remove' not provided by package
  'Rcpp'"). Builds must link the user-library RInside:
  `-L/home/office/R/x86_64-pc-linux-gnu-library/4.6/RInside/lib/libRInside.so -L-lR`
- Running requires `R_HOME=$(R RHOME)` and
  `R_LIBS_USER=/home/office/R/x86_64-pc-linux-gnu-library/4.6`.
- `baser.d`'s mir branch needs `-version=mir` and the repo root on the
  import path (`-I=<repo root>`, which also provides `dstats`/`mir`).
- The testing Makefile's `$(LINK)` points at the broken system RInside;
  the targets were built manually with the flags above.

## Follow-ups not done

- Allocating result vectors through the R API (`Rf_allocVector` +
  non-eval constructors) instead of `evalR("double(n)")` - would remove
  the last per-call eval from both work items.
- Phases 2-5 of the CRAN wrapping plan (introspection script,
  metadata-driven typed wrappers, escape hatches/tests, native hot
  paths) - Phase 1 is the foundation for all of them.
- Silencing R's stderr output on caught errors (would need `tryCatch`).

---

## 3. Wrapper generator prototype (tools/) - added later in the session

Goal: automated, idiomatic-D wrappers for CRAN packages, target syntax
`import cran.vars; VAR(y: returns, p: 2, ic: "AIC").send`.

Files:
```
tools/introspect.R                 NEW  (package -> JSON metadata: formals, defaults)
tools/gencran.py                   NEW  (JSON -> D module generator prototype)
tools/vars.json                    NEW  (introspected vars 1.6.1 metadata)
tools/preview/cran/vars_gen.d      NEW  (generated sample, struct + .send style)
tools/preview/cran/vars_genf.d     NEW  (generated sample, named-function style)
tools/preview/test_gen.d          NEW  (16 end-to-end tests, all passing)
betterr/rcall.d                    modified (added rwrap(); an OptArg experiment was
                                               added and then reverted - see below)
```

### D language findings that shaped the design (verified with LDC 1.39 / D 2.109)

- D has NO `S(field = value)` named struct literals; that syntax parses as
  assignment expressions. D 2.108+ (DIP1030) added named arguments with
  COLON syntax: `S(field: value)` for struct literals and
  `f(param: value)` for function calls. Unknown names and duplicates are
  compile errors; unmentioned fields/params take their default
  initializers; any order and skipping are allowed; positional calls
  still work; a missing required parameter is a compile error.
- D does NOT use constructors for implicit conversions except in variable
  initialization - not in function argument passing, not in struct
  literal fields, not in assignment. Template constructors never convert
  implicitly anywhere.
- alias this conversions (Vector/Matrix/... -> RData) work in EVERY
  context (init, positional/named args, struct literals, assignment).
- Standard conversions (int -> double, bool -> int) work everywhere.
- opAssign overloads work in assignment context.
- Typesafe variadics accept a plain array argument.

Consequence: constructor-converting wrapper types (an OptArg experiment
was written and reverted) cannot be used as parameter/field types at
call sites. The generated code therefore uses:
- RData for data arguments (alias this converts Vector/Matrix/etc.
  everywhere); null-data RData means "unset, omit from the call".
- Sentinel-typed scalars for optional scalar formals, inferred from the
  R default: double = double.nan (numeric), string = null (string and
  c("a","b") choice defaults), int = -1 (logical, forwarded as R logical
  via `boot != 0`). Unset sentinels are omitted, so R applies its own
  defaults and missing() semantics are preserved.
- Required formals are typed RData and enforced (runtime in struct
  style, compile time in function style). Required scalar arguments
  (e.g. rnorm's n) have no implicit conversion to RData; pass them via
  the new betterr.rcall.rwrap(): `rnorm(n: rwrap(100))`.
- Generated bodies forward through arg() (explicit conversion), because
  SumType's template constructor cannot convert implicitly either.
- R's "..." formal becomes a NamedArg[] dots field/parameter.

### Generated sample (struct style, from vars 1.6.1)

```d
struct VAR {
  RData y;                        // R: y (required)
  double p = double.nan;          // R: p = 1
  string type = null;             // R: type = c("const", "trend", "both", "none")
  RData season;                   // R: season = NULL
  RData exogen;                   // R: exogen = NULL
  RData lagMax;                   // R: lag.max = NULL  [mangled]
  string ic = null;               // R: ic = c("AIC", "HQ", "SC", "FPE")
  RData send() { /* forwards set fields via arg() to callR("vars::VAR", args) */ }
}
```

Usage (both styles verified end-to-end against direct R calls):

```d
auto est = VAR(y: returns, p: 2, ic: "AIC").send;   // struct style
auto est = cran.vars_genf.VAR(y: returns, p: 2, ic: "AIC");  // function style
```

16/16 tests pass: coefficients identical to direct R calls (all.equal),
omitted args match R defaults, required-arg enforcement message,
rewrapped scalars (rwrap), spec reuse with mutation, mangled names
(lagMax, archTest, bootRuns, vcov_), logical sentinels (boot: true),
positional calls (function style).

### Known limitations of the prototype

- Numeric formals are forwarded as R doubles (R integer-ness is lost;
  callR maps long -> double by convention). Curated overrides can fix
  specific functions.
- Type inference from defaults is heuristic; a curated override file is
  the planned escape hatch.
- Requires D >= 2.108 for named arguments (both styles).
- Note: your original `VAR(y = returns, ...)` syntax does not compile in
  D; the colon form `VAR(y: returns, ...)` does.

---

## Decision: .send struct style is the chosen wrapper form

The struct + .send style was chosen as the default wrapper form (the
function/named-parameter style remains available via
`python3 tools/gencran.py --style function` and was verified working,
but its preview module and tests were removed to keep the tree focused).

- tools/gencran.py: struct style is the default (--style defaults to
  "struct"); docstring updated to mark it as the chosen design.
- tools/preview/cran/vars_genf.d (function-style sample): removed.
- tools/preview/test_gen.d: trimmed to struct-style tests only
  (10 checks, all passing after regeneration with default flags).

Final target syntax (D >= 2.108, colon named arguments):

```d
import cran.vars;
auto est = VAR(y: returns, p: 2, ic: "AIC").send;
```

---

## Generated wrapper module moved to cran/newvars.d

The generated output now lives in the repo's real `cran/` directory
alongside the hand-written modules, as module `cran.newvars` (file
`cran/newvars.d`; the name avoids clashing with the existing
hand-written `cran/vars.d`, module `cran.vars`).

- Regenerated with:
  `python3 tools/gencran.py tools/vars.json --module cran.newvars --out cran/newvars.d`
  (the generated header now carries these exact regeneration
  instructions).
- `tools/preview/cran/vars_gen.d` (and the now-empty preview `cran/`
  directory) removed; superseded by `cran/newvars.d`.
- `tools/preview/test_gen.d`: import updated to `cran.newvars`.
  The test still lives in `tools/preview/` (only the generated module
  moved); it now compiles with just `-I=<repo root>` on the import path.
- Re-verified after the move: build clean, all 10 struct-style
  end-to-end tests pass against the module at its new location
  (coefficients identical to direct R calls, defaults, required-arg
  enforcement, rwrap, mangled names, logical sentinels, spec reuse).

Current layout:
```
cran/newvars.d                 generated vars wrappers (module cran.newvars)
tools/introspect.R             package -> JSON metadata
tools/gencran.py               JSON -> D module generator (struct style default)
tools/vars.json                introspected vars 1.6.1 metadata
tools/preview/test_gen.d       end-to-end tests for the generated module
```

To wrap another package: `Rscript tools/introspect.R <pkg> <meta.json>`
then `python3 tools/gencran.py <meta.json> --module cran.<pkg> --out cran/<pkg>.d`.

---

## Wrapper test moved to testing/testnewvars.d

The end-to-end test for the generated wrappers moved from
`tools/preview/test_gen.d` to `testing/testnewvars.d`, following repo
convention; `tools/preview/` was removed.

- `testing/Makefile`: new `newvars` target:
  `ldmd2 -i testnewvars.d -of=newvars.exe -I$(REPO) $(LINK)`
  (`-I$(REPO)` puts the repo root on the import path so `cran.newvars`
  and `betterr.*` resolve to the real sources; set `REPO` at the top of
  the Makefile, which currently holds the placeholder `PATH/TO/betterr`).
- Re-verified after the move: build clean, all 10 checks pass
  (`ALL GENERATED WRAPPER TESTS PASSED`).
- Note: as with the other targets, `$(LINK)` in the Makefile points at
  the system RInside, which is broken on this machine - build manually
  with the user-library RInside flags documented above.

Final layout:
```
cran/newvars.d                 generated vars wrappers (module cran.newvars)
testing/testnewvars.d          end-to-end tests (make newvars)
testing/Makefile               + newvars target
tools/introspect.R             package -> JSON metadata
tools/gencran.py               JSON -> D module generator (struct style default)
tools/vars.json                introspected vars 1.6.1 metadata
```

---

## 4. base/ wrapper tree for core R packages (generated)

Goal: wrap the exports of base R itself (not just CRAN packages) with
the same struct + .send generated wrappers, held in a new `base/`
directory at the repo root, split into smaller files.

Decisions (made with the user):
- Split scheme: one file per R package; the base package itself (1407
  exports) is split further by primary Rd \keyword into topic files
  under `base/base/`.
- Scope: core subset - base, stats, utils, graphics, grDevices
  (~2300 exports; 2091 wrappers generated after filtering).
- Overlap with native D code: functions that have native
  implementations in betterr/baser.d are SKIPPED (skip list in
  tools/native_skip.txt), so generated wrappers never clash with the
  fast native paths.

Layout (37 files, ~37.6k lines, all compile-clean with LDC 1.39):
```
base/
  all.d                 module base.all - public-imports all 36 modules
  stats.d               module base.stats      (461 wrappers)
  utils.d               module base.utils     (232)
  graphics.d            module base.graphics   (88)
  grDevices.d           module base.grDevices  (134)
  base/<keyword>.d      module base.base.<keyword>  (31 topic files for
                        the base package: math, character, array, list,
                        programming, utilities, internal, misc, ...)
```

Pipeline (new/extended tools):
```
tools/introspect.R      extended: emits per-function "keyword" (primary
                        Rd \keyword) and "args_source" ("formals" /
                        "usage" / "none"). Primitives have NULL
                        formals(), so their argument lists are parsed
                        from the Rd \usage section (239 base functions
                        recovered this way; only 19 remain unknown, all
                        replacement functions like names<- or internals).
                        Rd flattening rules verified against
                        tools::Rd_db output: \dots -> "...", \S3method
                        (not \method) -> generic name, named args are
                        list TAGS in R parse trees (not `=` calls),
                        comment lines (% and #) stripped.
tools/gencran.py        refactored: module emission extracted into
                        emit_module() (regenerating cran/newvars.d from
                        tools/vars.json is byte-identical - verified by
                        diff). See also the required-args change below.
tools/genbase.py        NEW driver: filters (syntactic names only,
                        R reserved words out, native_skip.txt out,
                        args_source "none" out with report), groups the
                        base package by keyword, shares one used-names
                        set per package across topic files (avoids
                        cross-file struct-name collisions), emits
                        base/all.d.
tools/native_skip.txt   NEW: R names with native D versions in baser.d
tools/meta/<pkg>.json   NEW: introspected metadata for the 5 packages
```

Regenerate everything:
```
for p in base stats utils graphics grDevices; do
  Rscript tools/introspect.R $p tools/meta/$p.json
done
python3 tools/genbase.py
```

### DESIGN CHANGE: required args are relaxed to omission

Previously no-default ("required") formals were enforced with
enforce() in send(). Empirical finding: 1132 of 1363 base functions
have at least one no-default formal, and many are OPTIONAL in
practice because the R body uses missing() - e.g. lm's
formula/data/subset/weights/na.action (lm(formula) works in R),
graphics::plot's y (plot(x) works), and grDevices::pdf, whose
formals pairlist in R 4.6 literally has empty defaults for width,
height, onefile, ... (defaults moved into the body). Strict
enforcement would have made most of the tree demand arguments R
itself treats as optional. Decision (user-approved): unset
no-default fields are OMITTED from the call and R applies its own
semantics. Truly missing required arguments still fail - R raises
"argument is missing" and callR converts it to a catchable
Exception (verified: gamma() without x throws; VAR() without y
still rejected in testing/testnewvars.d, now via R's own error
message). cran/newvars.d was regenerated with the same relaxed
semantics; all 10 cran tests still pass.

### Verification

- All 37 base/ modules + cran/newvars.d compile clean
  (ldmd2 -c -o- -I=<repo root>).
- testing/testgenbase.d (NEW, Makefile target `genbase`): 9 checks,
  all passing - gamma (primitive, usage-recovered formals), missing
  arg throws catchable Exception, toupper, c() via dots, rnorm,
  lm(formula:data:) matching a direct R call coefficient-for-
  coefficient (demonstrates relaxed required args), sessionInfo,
  pdf + module-qualified plot(x) + devOff producing a real PDF,
  and compile-time static asserts that sum/mean/abs are NOT
  generated (skip list).
- testing/testnewvars.d re-run after the relaxation: 10/10 pass.

### Known limitations

- Ambiguous names across modules: only 2 of 2091 structs collide -
  `C` (stats::C vs base::C, genuinely different functions) and
  `plot` (same re-exported generic in base.graphics and
  base.base.hplot). Use module-qualified construction, e.g.
  `base.graphics.plot(x: pts)`. Similarly, generated names can
  collide with Phobos when both are imported (hit in the test:
  base::exists vs std.file.exists) - qualify with std.file.exists.
- Type inference from defaults is heuristic (numeric formals are
  forwarded as R doubles; non-literal defaults become RData fields,
  e.g. pdf's file, which is passed as pdf(file: rwrap("path"))).
- Operators and non-syntactic exports (%in%, [, +, names<-, ...)
  are skipped; reach them via callR/rawCode.
- Functions whose formals could not be determined (19 in base, all
  replacement functions/internals) are skipped and reported.
- Requires D >= 2.108 for named arguments.

---

## 5. Passing D functions to R: betterr/dfunc.d (funcptr-based)

Question: what if an R function takes a FUNCTION argument (nloptr's
eval_f, optim's fn)? Two answers, both verified end-to-end:

1. R-side closures: pass `rwrap(rawCode("function(x) ..."))` into any
   RData-typed field (verified with optim and nloptr via callR).
2. D-side functions: the user's funcptr package
   (https://github.com/bachmeil/r-funcptr, installed at
   /usr/local/lib/R/site-library/funcptr) provides .Call routines
   'callfunction'/'callfunction2' that invoke a D function through an
   external pointer. New module betterr/dfunc.d wraps this pattern:

```d
extern(C) Robj rosen(Robj par) { ... }   // extern(C) is required!
auto fn = dFunction!rosen;               // RData holding an R closure
auto res = callR("nloptr::nloptr",
  arg("x0", arg("eval_f", fn), ...);
// context-carrying variant:
Target tgt = Target(3.0, 4.0);
auto wfn = dFunction!hitTarget(&tgt);     // f(par, data), data = external ptr
```

Design points:
- The helper binds the external pointer to a temporary R name, then
  builds the closure with `local({ p <- name; function(par) .Call(
  'callfunction', p, par) })` so the closure captures the pointer BY
  VALUE in its enclosing environment. This matters because RData's
  destructor rm()s the temporary binding when the helper returns -
  a closure referencing the name would break; capturing the value
  keeps the SEXP reachable from the closure until R's GC collects it.
- funcptr is loaded on first use via base::requireNamespace (loading,
  not attaching, suffices for string-name .Call resolution).
- Requires R >= 4.5 (R_MakeExternalPtrFn / R_ExternalPtrAddrFn; both
  already declared in betterr/r.d).
- betterr/everything.d now public-imports betterr.dfunc.

Verified (testing/testdfunc.d, Makefile target `dfunc`, 3/3 pass):
- nloptr optimized a D-written Rosenbrock objective to (1,1),
  objective 1.7e-25.
- The SAME closure, reused after dFunction returned, converged through
  the generated base.stats optim wrapper (proves closure lifetime).
- The data-pointer variant (D struct Target passed via
  R_MakeExternalPtr + R_ExternalPtrAddr) converged to exactly (3,4) -
  also confirming callfunction2's argument order f(par, data).

Environment gotcha (cost some debugging): embedded R via RInside does
NOT include the site libraries in .libPaths() (only the user library
and /usr/lib/R/library), while Rscript does. funcptr lives in
/usr/local/lib/R/site-library, so tests must run with
R_LIBS_SITE=/usr/local/lib/R/site-library:/usr/lib/R/site-library
(or funcptr must be installed into the user library). The dFunction
error message now says this.

Caveats documented in the module header: D exceptions must not escape
the callback; D GC data touched by the callback must be kept alive by
the caller; per-call .Call/marshalling overhead pays off only for
expensive objectives.

Also verified this session (scratch test, not kept): package data is
accessible from D via rwrap(rawCode("datasets::cars")) - modern R
exposes lazy package data through pkg::name and
get(name, envir=asNamespace(pkg)); data(package=pkg)$results lists
all datasets. A packageData(name, pkg) helper was proposed but NOT
built (user chose the dFunction work first).

---

## 6. packageData(name, pkg) - accessing package datasets from D

Added to betterr/rcall.d (automatically available via everything.d's
existing public import of betterr.rcall):

```d
auto cars   = packageData("cars", "datasets");
auto boston = packageData("Boston", "MASS");
auto fit    = lm(formula: rwrap(rawCode("dist ~ speed")), data: cars).send;
```

Implementation: `callR("base::getExportedValue", arg("ns", pkg),
arg("name", name))` - the same mechanism R's `pkg::name` desugars to.
Mechanism selection was empirical:
- get(name, envir=asNamespace(pkg)) FAILS for lazy data even with
  inherits=TRUE (lazy data does not live in the namespace env; an
  earlier apparent success with datasets::cars was actually finding
  cars on the search path, since Rscript attaches datasets).
- getExportedValue handles lazy data correctly, loads the namespace
  on demand, and produces clean errors ("'nope' is not an exported
  object from 'namespace:datasets'", "there is no package called
  'noSuchPkg'").
- Arguments go through callR by name, so no R code is built from
  user input (no injection risk, unlike rawCode concatenation).

Limitation (documented in the doc comment): covers exported objects
and lazy-data packages (the modern default); old-style packages whose
data must be loaded with data() are not covered - use
rwrap(rawCode("data(...)")) for those.

Verified (testing/testpkgdata.d, Makefile target `pkgdata`, 5/5
pass): cars from datasets (50x2 data.frame), lm on package data
matching a direct R call coefficient-for-coefficient, Boston from
MASS (506 rows, namespace loaded on demand), and both error cases
(unknown name, unknown package) throwing catchable Exceptions.
Regression: testing/testrcall.d still passes after the rcall.d edit.

---

## 7. RInside and funcptr dependencies removed (link only libR)

Goal: eliminate the RInside package dependency (move the embedding code
into betterr) and the funcptr package dependency (move its functionality
into betterr), so a program only needs to link the R shared library and
know where R packages are installed. Decisions (user-approved):
evalR throws catchable exceptions instead of aborting; .libPaths is
auto-fixed at startup; Windows best-effort (untested); RInside removed
completely (no fallback).

### betterr/r.d - RInside replaced with pure-D libR implementations

The 5 RInside entry points (setupRinC, teardownRinC, evalInR,
evalQuietlyInR, passToR - formerly extern(C) links into
libRInside.so) are now D functions over the libR API. All public
wrapper names/signatures (startR, closeR, evalR, evalRQ, toR) are
unchanged, so no caller needed changes.

- setupRinC: Rf_initialize_R(argc, argv) + R_Interactive = FALSE +
  setup_Rmainloop() + fixLibPaths(). Requires R_HOME on Unix (enforced
  with a clear message); on Windows R.dll discovers R_HOME itself
  (environment or Registry, via get_R_HOME in
  src/gnuwin32/embeddedR.c which is compiled into R.dll).
- teardownRinC: Rf_endEmbeddedR(0).
- evalInR: R_ParseVector + element-by-element R_tryEval. KEY GOTCHA:
  R's C-level eval() treats an EXPRSXP as SELF-EVALUATING (returns it
  unchanged - verified in src/main/eval.c), so the parsed expression
  vector must be evaluated element by element (what R-level eval()
  does). Intermediate results are protected across iterations.
  Throws a catchable D Exception on parse/eval errors (BEHAVIOR
  CHANGE: RInside threw a C++ exception through D frames, which
  aborted the process). Returns an UNPROTECTED Robj (same contract
  as RInside: callers must bind/protect before further allocation).
- evalQuietlyInR (@nogc, for destructors): same loop, errors ignored.
  Required @nogc annotations on the extern(C) declarations of
  Rf_protect, Rf_unprotect, Rf_mkString, R_tryEval, R_ParseVector,
  Rf_length, VECTOR_ELT (D's @nogc is transitive).
- passToR: Rf_protect + Rf_defineVar(Rf_install(name), x, R_GlobalEnv)
  + Rf_unprotect.
- fixLibPaths(): after init, adds R_LIBS_SITE/R_LIBS_USER entries and
  the standard site library directories (/usr/local/lib/R/site-library,
  /usr/lib/R/site-library on Unix) to .libPaths() when they exist but
  are missing. Embedded R does not pick up site libraries the way
  Rscript does. Never fails startup (errors swallowed).
- Startup args: "R --slave --no-save --no-restore" (--slave suppresses
  the banner; warnings still print).

### Why not Rf_initEmbeddedR (Unix)

Rf_initEmbeddedR (src/unix/Rembedded.c) = Rf_initialize_R + FORCED
R_Interactive = TRUE + setup_Rmainloop(). setup_Rmainloop() (main.c)
is where the user profiles are sourced, so profiles always saw
interactive()==TRUE and ran interactive-only branches - e.g. the
user's ~/.Rprofile calls rspm::enable(), which traced
install.packages/update.packages inside every embedded session.
Replicating the sequence with R_Interactive = FALSE before
setup_Rmainloop() fixes this. On Windows, R.dll's own Rf_initialize_R
(src/gnuwin32/embeddedR.c) does NOT force R_Interactive between init
and setup_Rmainloop, so the same sequence applies there.

### betterr/dfunc.d - funcptr replaced with self-registered routines

- callfunction/callfunction2 are now extern(C) D functions in dfunc.d
  (extract the D function pointer via R_ExternalPtrAddrFn and invoke
  it), registered on first use with
  R_registerRoutines(R_getEmbeddingDllInfo(), ...) - the Rdynload.h API
  documented as "to be used by applications embedding R to register
  their symbols" (marked "Not API", so subject to change).
- The .Call('callfunction', p, par) string lookup in the generated
  closures resolves the embedding-registered routines without changes.
- The funcptr requireNamespace check and its R_LIBS_SITE error message
  are gone; dfunc.d no longer depends on any R package.
- New declarations in r.d: DL_FUNC, DllInfo (opaque), R_CallMethodDef,
  R_getEmbeddingDllInfo, R_registerRoutines. Note: R_CallMethodDef has
  a const member, so the routine list must be built as a struct
  literal, not by assignment.

### Verification (all linking ONLY -L/usr/lib/R/lib/libR.so)

- testing/testrcall.d: 33/33 (includes the quadprog differential test,
  which needs the site library - proving the .libPaths auto-fix; no
  R_LIBS_SITE was set).
- testing/testdfunc.d: 3/3 - nloptr + D objective, closure reuse
  through generated optim wrapper, data-pointer variant. No funcptr
  installed/loaded, no R_LIBS_SITE.
- testing/testnewvars.d 10/10, testgenbase.d 9/9, testpkgdata.d 5/5.
- testing/testbase.d (-version=mir): output byte-identical to the
  pre-session baseline (/tmp/baser_baseline_output.txt).
- Startup output is clean: no banner (--slave), no profile noise
  (R_Interactive=FALSE before setup_Rmainloop), warnings still visible.

### Build/config changes

- testing/Makefile: LINK=-L/usr/lib/R/lib/libR.so (was libRInside.so
  + -lR).
- install.d: locates libR via `R RHOME` instead of
  find.package('RInside'); generated Makefiles link libR.so only.
- docs/compiling.md rewritten (link libR only, R_HOME at runtime,
  Windows notes); docs/installation.md, docs/example.md, docs/wsl.md
  updated; docs/funcptr.md rewritten to document betterr.dfunc as the
  built-in mechanism (funcptr kept as historical note).
- docs/numerical.md and blog/ still mention RInside as historical
  narrative - left as-is.
- betterr/rwin.d: deprecated experiment. loadRFunctions now loads only
  R.dll (rinsidepath parameter and the RInside GetProcAddress wiring
  removed); the wrappers referencing the old RInside entry points are
  commented out; header marks the module deprecated in favor of
  betterr.r. It was never finished (most of its extern(C) block was
  already commented out).

### Windows checklist (UNTESTED - for verification on a Windows machine)

The Windows code path in r.d is best-effort. What to verify:
1. Link: r.d's extern(C)/__gshared declarations resolve against R.dll's
   import library from Rtools (R_Interactive, R_GlobalEnv, R_NilValue
   are exported - verified they are NOT in src/gnuwin32/Rdll.hide, and
   R.def is auto-generated from all globals minus that list). If the
   link fails on R_Interactive, that line can be dropped (consequence:
   profiles see interactive()==TRUE on Windows).
2. Runtime: R.dll on PATH (or loaded from full path); R_HOME discovery
   from environment or Registry works (get_R_HOME).
3. R.dll's own Rf_initialize_R (src/gnuwin32/embeddedR.c) installs
   console callbacks that read stdin (myReadConsole does fgets) -
   with R_Interactive=FALSE the REPL never runs so ReadConsole should
   never be called, but watch for blocking reads.
4. Workspace restore: the Windows Rf_initialize_R does not call
   R_InitialData (no .RData restore) - confirm no surprising loads.
5. betterr/rwin.d is deprecated; use betterr.r with R.dll's import
   library instead of dynamic loading.

## 8. Dub support + layout consolidation on betterr/ subdir

Goal: clone the repo and use it from a D project via Dub
(`dub add-local` / `dub add-path`), with usage examples, while keeping
the install.d (-i compilation) workflow. Approved scope: Dub covers the
core only (betterr/ + dstats/); generated wrappers (base/, cran/) and
other trees stay opt-in via install.d. Canonical module layout is the
betterr/ subdir; repo root keeps tools (install.d, update.d, Makefile,
README, LICENSE).

Files changed or added:

```
dub.json                  NEW    (package recipe, see below)
.gitignore                NEW    (.dub/, dub.selections.json, *.o, *.exe,
                                  examples/dub/betterr-example)
betterr/rwin.d            modified (whole body wrapped in version(Windows);
                                  was breaking dmd/dub builds on Linux)
install.d                 modified (copies from betterr/ subdir, not root)
update.d                  modified (same)
Makefile                  modified (dep target copies betterr/*.d; LINK
                                  against libR.so; FUNCPTR dropped)
docs/dub.md               NEW    (full Dub guide)
docs/compiling.md         modified (pointer to docs/dub.md)
examples/dub/             NEW    (app.d, dub.sdl, README.md - verified)
```

### dub.json design

```json
{
  "name": "betterr",
  "description": "Embed R in D programs: R data structures, base R
                  functions, and installed R packages callable from D",
  "authors": ["Lance Bachmeier"],
  "license": "BSL-1.0",
  "targetType": "sourceLibrary",
  "sourcePaths": ["betterr", "dstats"],
  "importPaths": ["."],
  "lflags": ["-lR"]
}
```

- targetType sourceLibrary: consumers compile the modules they import.
- sourcePaths betterr + dstats only. Excluded: gsl/ and gretl/
  (ImportC .c files), mir/ (vendored; version(mir) users add mir
  themselves), cran/ and base/ (generated wrappers, opt-in),
  testing/ (many main()s), tools/, examples/. install.d/update.d have
  main() and must never be in a dub sourcePath.
- importPaths ["."] (repo root) so `import betterr.vector`,
  `import dstats.summary` etc. all resolve.

### KEY GOTCHA: use lflags, not libs

`"libs": ["R"]` makes dub 1.43 resolve the library via pkg-config
(`pkg-config --libs libR` comes from R's libR.pc and returns
`-I/usr/share/R/include -Wl,--export-dynamic -fopenmp -L/usr/lib/R/lib
-lR`). The `-fopenmp` in that output breaks the link ("-f may not be
used without -shared"). Using `"lflags": ["-lR"]` avoids pkg-config
entirely. On machines where libR.so is not on the default linker path
(this machine has root-owned /lib/libR.so -> R/lib/libR.so symlinks,
so plain -lR works here), consumers pass the path themselves:
`DFLAGS="-L-L$(R RHOME)/lib" dub build` (double -L for dmd/LDC).

### Verified example (examples/dub/)

app.d imports betterr.r, betterr.rcall, betterr.vector; starts R,
builds Vector([1.0,2.0,3.0,4.0]), calls callR("mean", arg("x", v)),
prints the result, closes R. dub.sdl:

```
name "betterr-example"
targetType "executable"
sourcePaths "."
importPaths "."
dependency "betterr" version="*"
```

Verified end-to-end with both dmd and ldmd2 (LDC 1.39): after
`dub add-local /path/to/betterr` in the betterr repo, `dub build && 
R_HOME=$(R RHOME) ./betterr-example` in examples/dub prints
`mean of 1:4 = 2.5`. Build artifacts cleaned from the example dir.

Consumer flow (docs/dub.md has the full recipes):

```
# one time, in the betterr clone:
dub add-local /path/to/betterr        # or: dub add-path /path/to/betterr
# in the consumer project (dub.sdl/dub.json with dependency "betterr"):
dub build
R_HOME=$(R RHOME) ./myapp             # R_HOME is required on Unix
```

### install.d workflow kept and verified

Root install.d/update.d now copy from the betterr/ subdir (canonical
layout). Verified: `rdmd ./install.d <dir> myapp.d` copies the full
current module set (18 files incl. rcall.d, dfunc.d; no install.d/
update.d) plus dstats/, gsl/, gretl/ and a Makefile into <dir>, and
`ldmd2 -i myapp.d -L/usr/lib/R/lib/libR.so` compiles cleanly there.
(The final run of the test binary was blocked by session approval
timeouts, not by a code problem; the same binary pattern ran fine in
the dub example.)

### Layout consolidation (main repo)

The main repo was left split by earlier merge scripts: root *.d modules
are a mix of stale and current, and main-repo betterr/ held only 6
files. Section 8 establishes betterr/ as canonical. A consolidation
script (merge8.sh in the working copy) copies the full current
betterr/*.d set into the main repo's betterr/, git-rms the root module
files, and copies dub.json, .gitignore, examples/dub/, docs/dub.md and
the updated install.d/update.d/Makefile/docs. Root keeps only tools.

### Oddities noted (cosmetic, unresolved)

- With DFLAGS set in the environment, dub 1.43 prints
  `Performing "$DFLAGS" build` instead of `"debug"`; builds still
  work correctly.

## 9. Canonical setup documentation (docs/setup.md)

Goal: one up-to-date doc covering both project setup workflows (Dub and
install.d). Previously the information was split across docs/dub.md
(Dub only), docs/compiling.md (stale symlink-era instructions), and
docs/installation.md (requirements only, no instructions).

Files changed or added:

```
docs/setup.md       NEW    (canonical guide: Dub workflow, install.d
                            workflow, common gotchas - libR linker flags,
                            libs-vs-lflags pkg-config trap, R_HOME,
                            R >= 4.5, Windows notes)
docs/setup.html     NEW    (generated via pandoc + template.html)
docs/dub.md         modified (now a short pointer to setup.md; full
                            content moved there - avoids two diverging
                            copies of the same instructions)
docs/compiling.md   modified (stale "create a symlink subdirectory"
                            paragraph replaced with a pointer to
                            setup.md; libR/Matrix finding reference
                            sections kept)
docs/index.md       modified (Usage list: added setup.html link first)
docs/Makefile       modified (pandoc rule for setup.md)
docs/*.html         regenerated (setup, dub, compiling, index)
merge8.sh           modified (copies docs/setup.md; header notes the
                            manual index.md line for the main repo,
                            whose index.md is newer than the working
                            copy's and is therefore not overwritten)
```

NOTE for the main repo merge: docs/index.md in the main repo is newer
than the working copy's (Github link, "why keep working" entry), so
merge8.sh does not copy it. After running merge8.sh, add this line to
the main repo's docs/index.md Usage list by hand:

```
- [Setting up a project (Dub or install.d)](setup.html)
```

Then regenerate HTML in the main repo: `cd docs && make`.
