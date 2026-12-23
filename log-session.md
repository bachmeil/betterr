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

## 10. RData redesign, migration steps 1-2 (preserve-based handles)

Design note: docs/rdata-redesign.md (full rationale, design, migration
plan steps 1-5, tradeoffs). This section covers the implementation of
steps 1-2.

### What changed and why

The old RData managed an R object's lifetime through a generated
variable name in R's global environment (construction bound
`x<timestamp><counter>`; the destructor parsed and evaluated
`rm(name)`), with a hand-rolled refcount. The copy constructor read the
new storage's uninitialized refcount, `free()` left other copies
dangling, the destructor called into R with no guard for R already
being closed, and `as(T)` was a hardcoded static-if chain. The new
design holds objects with R's preserve list (R_PreserveObject /
R_ReleaseObject) and automates refcounting with std.typecons'
SafeRefCounted (malloc'd store, postblit increments, payload destructor
runs when the last reference dies).

### Files changed

```
betterr/r.d          modified (step 1)
  + @nogc void R_ReleaseObject(Robj x);          (extern(C) decl)
  + @nogc void R_removeVarFromFrame(Robj sym, Robj frame);
  + @nogc bool rActive() { return rStarted; }    (exposes the existing
    private rStarted flag set by setupRinC/teardownRinC)
betterr/rdata.d      REWRITTEN (step 2)
  - RDataStorage struct, hand-rolled refcount/postblit/destructor,
    char[28] release buffer, buildRelease, this(RData rd) copy ctor
  + private static struct Payload { Robj x; Robj sym; string name;
    @nogc ~this() } - destructor does R_removeVarFromFrame(sym,
    R_GlobalEnv) (only if a name was bound) + R_ReleaseObject(x),
    both skipped when !rActive()
  + private SafeRefCounted!Payload payload; copies share it
  + this(Robj x): protect + preserve + unprotect (protect first -
    R_PreserveObject itself allocates), then wraps the payload
  + this(string code): evalR + preserve; NO name bound
  + this(Robj x, string name): legacy, preserves AND binds immediately
  + .name: on-demand binding (first access binds a fresh genRName()
    name via Rf_install + Rf_defineVar; recorded in the payload)
  + .x: read-only property, non-allocating, null when unset
  + .data: legacy compatibility property for the generated wrappers
    (base/, cran/), which test `.data !is null` ~2700 times to check
    whether an argument was set; returns the held Robj or null,
    non-allocating via payload.refCountedStore.isInitialized
  + update(): re-reads by name and swaps via reset()
  + reset(Robj): preserve new, rebind name if bound, release old
  + free(): immediate release + unbind, nulls the payload
  + as(T): generic - string/bool/double/int/long/ulong via r.d's
    scalar template, ANY wrapper type with a this(RData) constructor
    via is(typeof(T(this))), else a clear static assert
  - dropped the imports of matrix/vector/array/list/dataframe (the
    generic as(T) no longer names those types; also breaks the
    import cycle)
betterr/array.d      modified (array.d:178 `.x =` assignment ->
  rarray.data.update())
betterr/matrix.d     modified (matrix.d:28 `.x =` assignment ->
  data.reset(evalR(this.name ~ "[]")))
cran/matrix.d        modified (its two DenseMatrix constructors poked
  RDataStorage internals directly - new RDataStorage, manual name,
  manual refcount; rewritten to RData(evalR(...)) with the class
  assignment done inside local({ ... }) so no global variable is
  left behind)
testing/testrdata.d  NEW (test suite for the new semantics - see
  below)
```

### Compatibility notes

- Every existing pattern `evalR(fn ~ "(" ~ v.name ~ ")")` keeps
  working: the name string comes from .name itself, so the on-demand
  binding always exists before the code that uses it is evaluated.
- The test suites call genRName() and the two-arg constructor
  directly; both kept.
- `.x` is now read-only. The only two assignment sites in the
  codebase (array.d:178, matrix.d:28) were converted to update()/
  reset(), which do proper preserve/release bookkeeping (a raw
  pointer overwrite would leak the old object and leave the new one
  unpreserved).
- DataFrame has no this(RData) constructor, so as!DataFrame now fails
  with a clear static assert instead of the old latent broken branch
  (it was never instantiated anywhere).
- SafeRefCounted verification (read from the local Phobos source
  before designing around it): opAssign is copy-and-swap via a
  by-value parameter (correct semantics, handles null stores);
  postblit/destructor no-op on uninitialized stores; the
  this(return scope T val) constructor path uses moveEmplace, which
  obliterates the source after copying ("to avoid double freeing"),
  so SafeRefCounted!Payload(Payload(x)) cannot double-release;
  payloads with GC references (the name string) are added to GC
  scanning automatically.
- R_removeVarFromFrame argument order (symbol, environment) confirmed
  against R source (src/main/envir.c) since the header alone does not
  name the parameters.

### Verification status

Builds (ldmd2, -I.. from testing/, link only libR.so):

- Compiles clean: testrcall, testdfunc, testnewvars, testgenbase,
  testpkgdata, testlist, testvector, testmatrix, testdataframe,
  testlm, testarray, testrandom, testbase (needs -version=mir, as
  before), testcran, testpair (compile phase), testrdata (new).
- Pre-existing failures, verified NOT caused by this change:
  - testts: TS!freq template errors in ts.d - reproduced identically
    with the OLD rdata.d/r.d from the main repo as a control
    (.oldcheck scratch tree).
  - testcran/testpair link: dgeMatrix_* etc. are not dynamically
    exported from Matrix.so on this machine (nm -D count 0), so
    direct linking against the Matrix package never worked here.
- Ran and passed AFTER the rewrite: testrcall 33/33, testdfunc,
  testnewvars 10/10, testgenbase, testpkgdata, testlist (ran clean).
- NOT yet run (session approval prompts went unanswered): testrdata
  (the new suite - its run is the key remaining validation,
  especially the name-removal check that exercises
  R_removeVarFromFrame), testvector, testmatrix, testdataframe,
  testlm, testarray, testrandom, testbase vs the /tmp baseline.

### Follow-ups (migration steps 3-5, not started)

- Step 3: Vector/Matrix/List/DataFrame constructors from RData become
  payload-sharing views instead of re-evaluating name[].
- Step 4: baser.d mixins and other name-interpolating call sites
  convert to callR; tools/gencran.py should emit a non-legacy
  argument-set check instead of `.data !is null` when wrappers are
  next regenerated.
- Step 5: delete genRName, the on-demand name binding, the .data
  compat property, and ProtectedRObject from r.d.

## 11. RData migration steps 3-5 (partial): views, callR conversion

Continuation of section 10. Steps 3 and the baser.d/vector.d/random.d
core of step 4 are COMPLETE and verified; step 5 is partially done
(rcall.d no longer uses genRName). The remaining name-based surface is
mapped at the end.

### Step 3 - wrapper constructors are now views (COMPLETE)

Constructors that merely wrap an existing object now share the
SafeRefCounted payload instead of re-evaluating `name[]` in R:

```
betterr/vector.d   this(Vector/IntVector/BoolVector/StringVector v)
                   and this(RData rd) in all four structs -> views
                   (data = rd; rows/ptr cached from rd.x)
betterr/matrix.d   this(Matrix m) -> view (the old "force a copy" line
                   was a no-op: x[] is x in R); this(RData rd) -> view;
                   NEW this(RData rd) view on IntMatrix
betterr/list.d     this(List x) -> view; this(Robj obj) keeps its
                   duplicate semantics but name-free
                   (data = RData(Rf_duplicate(obj)));
                   this(RData rd) -> view (was: delegate to the
                   duplicating this(Robj))
betterr/dataframe.d this(DataFrame df) -> view; NEW this(RData rd)
                   view (also enables as!DataFrame, which previously
                   hit the static assert - DataFrame had no
                   this(RData) and the old as!DataFrame branch was
                   never instantiated)
```

Transformation constructors (DataFrame(this(Vector)),
Matrix(this(Vector)), opSlice, opIndex, ...) were left for step 4.

### Step 4 - callR conversion (baser.d, vector.d, random.d COMPLETE)

- rcall.d: NEW public `optArgs(string opt)` - parses option strings
  ("name = value, ...") into NamedArg[] for callR. Values stay as raw
  R code evaluated by R itself (via rawCode), so any R expression
  works ("base = exp(1)", "ties.method = 'average'"). Splitting
  respects quotes/brackets; segments without '=' become positional
  args; '=' that is part of ==/<=/>=/!= is not treated as assignment.
  This keeps the string-option API of the old mixins without binding
  names.
- baser.d: ALL seven mixin generators (function0-7) rewritten to emit
  callR-based code (arg("", x) positional first arg, optArgs(opt) for
  option strings, double[] overloads delegate to the Vector overload).
  summary() and the Quantiles struct converted (type passed as
  cast(int) to keep R integer semantics). The native round/signif
  string-opt FALLBACK paths (non-digit options) now go through
  callR+optArgs instead of name interpolation; double[] fallbacks
  delegate to the Vector overload. The version(mir) trimmed mean and
  the non-mir quantile(Vector, ...) functions converted too.
  baser.d now has ZERO live .name uses (comments only).
- vector.d: opSlice (all four vector structs), matrix(), rowMatrix(),
  opBinary +,-,*,/ (via callR("+"/"-"/"*"/"/" - primitives resolve
  through base::get), head, tail converted. vector.d now has ZERO
  .name uses. NEW import betterr.rcall (no import cycle: rcall
  imports only r and rdata).
- random.d: Sample.draw(), rgeom, rmultinom converted to callR
  (Sample.draw keeps the length-1 sample() workaround via a rawCode
  c(v, v) argument). NEW import betterr.rcall.
- matrix.d: NEW IntMatrix.this(RData) view (needed by rmultinom).

### Step 5 - partial

- rcall.d: callR() and rwrap() now use the one-argument RData(Robj)
  preserve constructor instead of RData(result, genRName()) - results
  are preserved with NO name bound (names bind only on .name access).
  genRName is gone from rcall.d; doc comments updated. testrcall's
  "result name is bound in R" check still passes because it accesses
  .name (on-demand binding) before exists().
- ProtectedRObject was NOT removed: it is deeply embedded in r.d
  (RString, RStringArray, getAttrib/setAttrib overloads, and ~5
  structs use it as a member - lines 352, 493, 577, 645, 991, 1122
  and more). Removing it is its own refactor: those structs need to
  move to preserve-based payloads first. rwin.d has its own separate
  copy (version(Windows), deprecated) and is unaffected either way.

### Verification (all after the changes)

- Builds clean (ldmd2 -I.. from testing/, link only libR.so):
  testrcall, testrdata, testvector, testmatrix, testdataframe,
  testlist, testlm, testarray, testrandom, testnewvars, testgenbase,
  testpkgdata, testdfunc, testbase (-version=mir), plus a non-mir
  compile+run check of baser.d's else branch (quantile conversions:
  quantile(v, 0.5) = 2.5 correct).
- Runs: testrcall 33/33, testrdata 28/28 (extended with checks for
  the converted vector.d functions: opBinary +,-,*,/, head, tail,
  matrix(), rowMatrix(), opSlice - all pass, confirming primitives
  resolve through base::get), testnewvars/genbase/pkgdata/dfunc all
  PASS, testvector/testlist/testmatrix/testdataframe/testlm/
  testarray/testrandom exit 0, and testbase (mir) output is
  BYTE-IDENTICAL to /tmp/baser_baseline_output.txt after every step.
- One test bug found and fixed during the session: testrdata used
  `1:4` (an INTEGER vector in R) with as!Vector, whose view constructor
  caches ptr = REAL(rd.x) - REAL() on an INTSXP is an R error. The old
  name-based constructor had the same hazard; the test now uses
  as.numeric(1:4). Worth knowing: wrapping an integer vector in
  Vector (vs IntVector) is invalid in both old and new code.

### Remaining name-based surface (for the next session)

Live .name uses, excluding comments (counted 2024-12-22 after the
conversions above; baser.d and vector.d are at zero):

```
betterr/matrix.d    44   opIndex/Submatrix/row/col extraction, svd/eigen,
                         crossprod/tcrossprod, solve, indexString helpers
betterr/ts.d        50   time-series wrappers (ARIMA, forecasts, ...)
betterr/list.d      16   opIndex/opIndexAssign ([[ and [[<- building),
                         names(), opSlice, dup()
betterr/lm.d        16   lm() formula building, LMFit accessors
betterr/dataframe.d  8   opIndex/column/row/setNames
betterr/array.d      4   RArray opIndex/opIndexAssign (note: opIndexAssign
                         references `rarray` instead of `this` - pre-existing
                         bug in a template that appears never instantiated)
betterr/dfunc.d      2   rawCode("local({ p <- " ~ ptrRD.name ~ ...)) -
                         needs a name-free way to pass external pointers
                         into R code (e.g. a callR(Robj closure, ...)
                         overload + function(p, f, d) formals)
betterr/plot.d       1   Plot struct stores the name STRING by design
                         (this(T)(T x) { name = x.name; }) - needs a
                         redesign to store RData, not a conversion
betterr/rdata.d      7   the legacy on-demand name path itself
betterr/rcall.d      2   false positives (doc prose; NamedArg.name)
cran/vars.d         11   older hand-written wrapper (pre-generator)
cran/rarima.d        4   older hand-written wrapper
testing/*.d         43   the test suites themselves verify via
                         evalR(... ~ x.name ~ ...) and call genRName
                         directly (testrcall, testnewvars, testgenbase)
base/, cran/ generated wrappers: thousands of `.data !is null`
                         argument-set checks (the .data compat property)
```

Recommended order for finishing: (1) list.d/dataframe.d/array.d
opIndex conversions need missing-argument support in rcall.d's
evalCall (an R_MissingArg marker) for patterns like x[i, ] and the
[[<- replacement functions; (2) matrix.d/ts.d/lm.d formula and
subsetting builders; (3) dfunc.d via a callR(Robj closure, ...)
overload; (4) plot.d redesign; (5) update tools/gencran.py to emit a
non-legacy argument-set check and regenerate base//cran/ wrappers;
(6) rewrite the testing/*.d name-based checks; (7) only then delete
genRName, the on-demand binding, the .data shim from rdata.d, and
migrate r.d's ProtectedRObject dependents.

## 12. Conversion continuation: list.d, dataframe.d, dfunc.d, matrix.d, lm.d accessors

Second conversion session. Items (1) and (3) from the recommended
order above are done, plus matrix.d (item 2's largest file) and lm.d's
accessor methods. baser.d, vector.d, matrix.d, list.d, random.d and
dfunc.d now have ZERO live .name uses.

### Infrastructure added

```
betterr/r.d       + extern __gshared Robj R_MissingArg; (missing-arg
                    marker for calls like x[i, ])
betterr/rcall.d   + struct MissingArg / missingArg() marker; added to
                    the RArgValue SumType, toRArgValue and valueSEXP
                    (Rf_protect(R_MissingArg) - balanced, harmless)
                  + NEW overload RData callR(Robj fn, NamedArg[] args...)
                    for already-resolved closures; the string overload
                    and the new one share a private callClosure()
                    helper (the old callR body, parameterized by the
                    error-message string)
```

Replacement-function calling conventions were verified against R
directly before converting: get("[["), get("[[<-"), get("[<-"),
get("names<-"), get("$") all resolve; [[<-(x, i, value=v) works with
value named (positional also works); [<- with a missing index works.

### Files converted

```
betterr/list.d     FULLY converted (was 16 uses). opIndex via callR("[["),
                   all opIndexAssign variants via callR("[[<-", ...,
                   arg("value", ...)) + data.reset(result.x), opSlice
                   via callR("["), names() via callR("names"), dup()
                   keeps its old aliasing semantics (x[] is x in R - it
                   was never a copy; documented). Arithmetic values are
                   passed as cast(double) to preserve the old behavior
                   of interpolating them as R numeric literals.
                   ALSO FIXED a pre-existing landmine: three
                   overlapping (T, long) opIndexAssign templates made
                   arithmetic assignment with a long index ambiguous;
                   merged into one template handling arithmetic and
                   wrapper types.
betterr/dataframe.d FULLY converted except the legacy Cat struct (1
                   use left). opIndex/column/row via callR("[") with
                   missingArg() for the empty index; setNames via
                   callR("names<-") + reset; ncol/nrow/length/names via
                   callR + as!long; this(Vector) via
                   callR("data.frame"). column(string name) preserved
                   its old BARE-SYMBOL behavior via rawCode(name)
                   (likely a latent bug vs opIndex(string), which
                   quotes - documented, not fixed).
betterr/dfunc.d    FULLY converted (was 2 uses + genRName). Both
                   dFunction variants now build a function FACTORY via
                   rwrap(rawCode("function(p) { force(p); function(par)
                   .Call(...) }")) and call it with the external
                   pointer(s) as arguments through the new
                   callR(Robj, ...) overload - the closure captures
                   the pointer in its environment, so it stays
                   reachable after the temporary RData dies. No names,
                   no genRName.
betterr/matrix.d   FULLY converted (was 44 uses). Constructors from
                   Vector via callR("as.matrix")/callR("matrix");
                   the string-building indexString family replaced by
                   a private indexArg() that returns NamedArg (Vector
                   indices converted eagerly with as.integer into a
                   keep-alive RData[]; AllElements -> missingArg();
                   arrays -> rawCode c(...); SliceIndex -> rawCode
                   start:end); opIndex(T1,T2) builds the call with
                   arg("drop", false); rowSums/colSums/rowMeans/
                   colMeans/row/column/columns via callR; all free
                   functions (matmul %*%, elmul, plus/minus/div/mul
                   scalar variants, t, solve, det, diag, kronecker,
                   crossprod, tcrossprod, cbind, rbind, SVD, Eigen)
                   via callR. indexString removed (was only used by
                   opIndex).
betterr/lm.d       Accessor methods converted (was 16 uses, 5 left):
                   summary construction, coefficients() via [[,
                   model()/unscaledCov() via [, nwCov/nwStdErrors/
                   whiteCov via callR("sandwich::..."), and the
                   nwCoefficients/whiteCoefficients multi-statement R
                   blocks rewritten as step-by-step callR pipelines
                   ([<- with missingArg for column assignment).
                   VERIFIED by diffing testlm output against a
                   pre-conversion baseline: identical except the
                   timestamp-based auto-generated variable names.
                   The 5 remaining uses are the lm() formula-building
                   entry points (lines 78-96), which pass R variable
                   NAMES into formula strings - converting them
                   name-free needs a design decision (substitute()/
                   environment-based formulas), deferred.
testing/testrdata.d extended from 52 to 83 checks covering all of the
                   above (list ops incl. type preservation, missingArg
                   row extraction, DataFrame accessors, Matrix
                   opIndex with every index type, row/column helpers,
                   and every converted free function incl. SVD/Eigen).
```

### Discoveries (behavior preserved, documented)

- List opIndex(string[]) APPENDS in R ([[<- by name on a fresh unnamed
  list extends it) - verified against R directly; the old code had the
  same quirk, the new test asserts the preserved behavior.
- det() returns -2.0000000000000004441 for [[1,2],[3,4]] (LU
  decomposition rounding) - prints as "-2"; tests must use epsilon
  comparisons.
- m[0, 1] with plain integer literals resolves to the pointer-based
  element accessor (non-template overload wins) - pre-existing D
  overload behavior; the converted opIndex(T1,T2) template handles
  SliceIndex/Vector/AllElements/array indices.
- An untyped [0, 1] array literal is ambiguous between opIndex(string)
  and opIndex(long[]) (D context-types literals); tests use typed
  variables.
- DataFrame.row() and column(string) have pre-existing quirks
  (REAL() on a data.frame row; bare-symbol column names) - preserved,
  documented, not fixed.

### Verification

All 14 suites build clean; testrcall 33/33, testrdata 83/83,
testnewvars/testgenbase/testpkgdata/testdfunc all PASS, all older
suites exit 0, testbase (mir) byte-identical to baseline, and testlm
output identical to its pre-conversion baseline modulo timestamp
names.

### Remaining surface (live .name uses, excluding comments)

```
betterr/ts.d        50   time-series wrappers (same patterns as matrix.d
                         plus ARIMA/forecast formula building)
betterr/lm.d         5   lm() formula-building entry points (lines
                         78-96) - need substitute()/environment design
betterr/array.d      4   RArray vararg opIndex/opIndexAssign (also has
                         a pre-existing `rarray` vs `this` bug in a
                         never-instantiated template)
betterr/rdata.d      7   the legacy on-demand name path itself
betterr/dataframe.d  1   legacy Cat struct apply(x.name)
betterr/plot.d       1   Plot struct stores the name string by design
betterr/rcall.d      2   false positives (doc prose, NamedArg.name)
cran/vars.d         11   older hand-written wrapper (pre-generator)
cran/rarima.d        4   older hand-written wrapper
testing/*.d         43   the test suites' own name-based checks
base/, cran/ generated wrappers: .data !is null argument-set checks
```

Next candidates: ts.d (mechanical, same patterns as matrix.d), the
lm.d formula entry points (design decision needed), then array.d,
plot.d, the cran hand-written wrappers, gencran.py + regeneration,
the testing files, and finally the step-5 deletions.

## 13. RData migration step 4 continuation: ts.d converted (all 41 live .name sites)

ts.d (time-series wrappers: RegularTS, AnnualTS, XTS, MultipleTS, MTS,
TSFit, lm) is now fully name-free. All R calls go through callR
(betterr.rcall); no variable names are bound in R.

### Conversion patterns used

- Constructors refactored: `this(string code)` now delegates to a new
  `this(RData d)` that initializes from the object directly (start/end
  read via `callR("start"/"end")` + `as.integer`). New public
  `this(RData, long[])` / `this(RData, long)` ctors wrap an object in
  `ts(...)` via callR, replacing string interpolation.
- window/lag/diff/pctChange: `callR("window", [arg("", data),
  arg("start", rawCode("c(...)")), ...])`; pctChange nests
  `callR("/", [diff(...), lag(...)])`.
- MTS/MultipleTS combination: new module-private `combineTS(values)`
  helper cbinding the series objects directly
  (`callR("na.omit", arg("", callR("cbind", args)))`) instead of
  interpolating their bound names.
- Column extraction: `callR("[", [arg("", data), arg("", missingArg()),
  arg("", varname)])`.
- colnames assignment: `callR("colnames<-", ...)` + `data.reset(...)`
  + explicit `ptr = REAL(data.x)` refresh.
- TSFit accessors: `[[`/`[` element extraction via callR; sandwich
  pipelines (nwCoefficients/whiteCoefficients) rewritten step-by-step
  with local RData temporaries instead of global `tmp`/`tmp2`
  variables (no more global-environment pollution).
- lm() formula building: the old code bound `lhs`/`rhs` globals and
  called `lm(lhs~rhs)`. New code builds a closure
  `function(lhs, rhs) lm(lhs ~ rhs)` via rwrap(rawCode(...)) and calls
  it with `callR(lmFn.x, [arg("lhs", lhs), arg("rhs", rhs)])` - the
  formula's symbols resolve in the closure's execution environment, so
  no globals are needed and the fit keeps working afterwards (the
  formula holds the environment). The options variant builds the
  closure signature dynamically, adding `subset`/`weights` parameters
  only when set (matching the old optional-argument behavior).
- XTS constructors use qualified `xts::xts` (loads the namespace on
  demand; strictly more robust than the old code, which required
  library(xts) to be attached).

### Pre-existing breakage found and fixed (ts.d never compiled before)

ts.d was entirely un-instantiated template code; testts.d did not
compile at all before this session (`TS` was undefined). Fixes made
while converting, each verified by the new smoke test:

1. Added the missing `template TS(long f)` alias (TS!1 = AnnualTS,
   else RegularTS!f). Without it nothing in the module could
   instantiate.
2. MTS/MultipleTS constructors took `this(long f)(TS!f[string])` -
   a template parameter cannot be inferred through an alias template,
   so these could never be called. Re-signed with the struct's own
   `freq` parameter. Same fix for the lm() overloads: signatures now
   use RegularTS!f/AnnualTS directly (identical types, working
   inference), plus AnnualTS overloads for f == 1.
3. Merged a duplicated AnnualTS `this(T)(T v, long s)` constructor
   and a duplicated `lm(TS!f y, MTS!f x, TSFitOptions)` definition
   (both made instantiation ambiguous).
4. `TSFitOptions.weights`: `assert(w !is null)` on a struct Vector
   could never compile (dropped); `_weights = &w` took the address of
   a by-value parameter (dangling pointer) - now `new Vector(w)`.
5. `lm(..., options)`: `offset1 = regdata.end - estimation.end` used
   an undefined identifier; corrected to `estimationEnd`.
6. MTS.init: `start = [s[0], s[1]]` assigned int[] to long[] (compile
   error); added casts.
7. MTS.rows() called asLong(long, long) for freq == 1 (no such
   overload); added a static-if branch `end - start + 1`.
8. RegularTS start/end init used hardcoded `TimePeriod(12)` even for
   quarterly series; now `TimePeriod(frequency)`.
9. MTS.colnames: old code called data.update() but left the cached
   `ptr` stale if R moved the object; now refreshes ptr after reset.
10. Typesafe variadic syntax: `lm(TS!f variables...)` (non-array type
    with ...) was invalid; corrected to `RegularTS!f[] variables...`.

Known pre-existing issues NOT fixed (documented, out of scope):
- `lm(TS!f y, MTS!f x, TSFitOptions)` cannot instantiate:
  MTS!f(y, x) has no matching constructor when x is already an MTS.
  Needs a cbind-based implementation. Kept for API compatibility.
- lm with options, f == 1: `min(options.end1, regdata.end)` treats an
  unset end1 (0) as a real bound, producing an empty subset.
- MTS.colnames appends to `names` rather than replacing (calling it
  twice accumulates).
- TSFitOptions.weights() getter dereferences _weights without a null
  check.

### Empirical findings (testing/testshare.d)

- R replacement functions (`[<-`) DUPLICATE their first argument even
  when the object is held only via the preserve list (no name bound):
  two independent RData wrappers around one SEXP stay independent
  after modifying one via callR. No in-place modification hazard for
  the name-free conversions.
- The closure-captured formula pattern works for lm including
  subset/weights arguments, and the fit remains fully usable
  (summary/residuals/fitted) after the closure returns.

### Verification

- New testing/testtsmoke.d instantiates and runs every converted
  path: RegularTS/AnnualTS construction + lag/lead/diff/pctChange/
  window/until/starting, MultipleTS/MTS (AA and vararg ctors, opIndex
  by name and index, mat, colnames), lm + all 16 TSFit accessors
  (incl. sandwich NeweyWest/vcovHC), lm with subset window, weights,
  and no-intercept options, annual lm, and XTS with real dates.
  Result: ALL OK.
- testing/testts.d (legacy, previously broken) now compiles clean.
- Regressions: testrdata 83/83, testrcall 33/33, testbase (mir)
  byte-identical to baseline, testlm identical to baseline modulo
  timestamp names.

### Remaining surface (live .name uses, excluding comments)

```
betterr/lm.d         5   lm() formula-building entry points (lines
                         78-96) - need substitute()/environment design
betterr/array.d      4   RArray vararg opIndex/opIndexAssign (also has
                         a pre-existing `rarray` vs `this` bug in a
                         never-instantiated template)
betterr/rdata.d      7   the legacy on-demand name path itself
betterr/dataframe.d  1   legacy Cat struct apply(x.name)
betterr/plot.d       1   Plot struct stores the name string by design
betterr/rcall.d      2   false positives (doc prose, NamedArg.name)
cran/vars.d         11   older hand-written wrapper (pre-generator)
cran/rarima.d        4   older hand-written wrapper
testing/*.d         43   the test suites' own name-based checks
base/, cran/ generated wrappers: .data !is null argument-set checks
```

ts.d is done. Next candidates: the lm.d formula entry points (design
decision needed - the closure pattern from ts.d may apply), then
array.d, plot.d, the cran hand-written wrappers, gencran.py +
regeneration, the testing files, and finally the step-5 deletions.

## 14. Migration step 4 completion: lm.d, dataframe.d Cat, cran wrappers, plot.d, array.d, testing files

All library code outside rdata.d's legacy name machinery is now
name-free. This section covers the second batch of conversions.

### lm.d (5 sites) - formula entry points via closures

- Object entry points `lm(y, x)` / `lm(y, x, conf)` now build a
  closure `function(y, x[, ..subset]) lm(y ~ x[- 1][, subset=..subset])`
  and call it with the objects directly (same pattern as ts.d).
- `lm(DataFrame, conf)`: the formula references df's columns by name,
  which resolve through the data mask, so no global binding is needed.
  data goes through a closure parameter so the stored call stays clean
  (`data = data`) instead of inlining the whole data.frame.
  `..subset` is dotted so a data column cannot shadow it when lm
  evaluates subset in the data mask.
- The string-based core `lm(string y, string x, ...)` is UNCHANGED and
  documented as the deliberate name-based escape hatch (subset/data
  are evaluated as R expressions and may reference data columns).
- Verified: testlm output byte-identical to the pre-conversion
  baseline EXCEPT the two Call lines, which now read `data = data`
  instead of the old generated name (intended cosmetic change). All
  coefficients, summary statistics, and sandwich adjustments are
  identical.

### dataframe.d (1 site) - legacy Cat struct

`Cat.apply(T)` passed `x.name` into a command string. Both apply
overloads now build the cat() call with callR through a shared
private applyArgs helper; the string overload keeps rawCode (escape
hatch), the template passes the object directly.

### cran/vars.d (11 sites) + cran/rarima.d (4 sites) - hand-written wrappers

- VAR.fit builds `vars::VAR` via callR with NamedArg[] (longs become
  R doubles via valueSEXP, matching the old numeric literals). The
  debug writeln(cmd) is dropped.
- VAREst accessors use `callR("$", ...)`; restrictions() does a
  single extraction instead of protect/eval/re-eval.
- ArimaFit constructors now take RData instead of a name string
  (API change, documented); arima() free functions re-signed with
  RegularTS!f/AnnualTS because template parameters cannot be
  inferred through the TS alias (same fix as ts.d). testarima.d now
  builds clean.
- testvars.d remains broken for pre-existing reasons unrelated to
  the migration (passes a DataFrame to fit(Matrix); VAREst has no
  print method). Not fixed - out of scope.

### plot.d (1 site) - Plot stores the object, not the name

Plot now holds an RData; create() issues pdf/plot/dev.off via callR.
Behavior note: the object is captured at construction time (the old
version plotted whatever the name pointed to at create() time).
testplot.d updated to `Plot(x)`.

### array.d (4 sites) - Subarray revived

Subarray was dead code with several pre-existing bugs; all fixed
during the conversion:
- The if/else chain had a plain `if` before the int branch, so long
  index arguments fell through to the else and always threw.
- Result dims/lengths were initialized from dim() of the PARENT
  array (wrong for sliced results) and result.length was never set;
  both now come from the result object itself (a dropped-to-vector
  result is treated as 1-d).
- `v.length` on IntVector did not exist (the member is `rows`).
- AllElements/_all already existed in betterr/r.d (an earlier grep
  missed them); no new definition was needed.
- opIndex/opIndexAssign build the `[` / `[<-` calls with callR;
  index values become R doubles matching the old literals; string
  indices (including opSlice-generated "1:3" ranges) go through
  rawCode; opIndexAssign captures the [<- result and resets
  rarray.data + refreshes ptr. testarray.d builds clean.
- D semantics confirmed by spec lookup: interval subscripts in
  multi-arg subscripts are rewritten to opSlice!(dim) calls whose
  results are passed to opIndex - which is what Subarray's
  string-returning opSlice(long dim) was designed for.

### testing files

Converted the incidental name uses: testdfunc.d ($ extractions via
callR), testdataframe.d (debug name prints removed), testgenbase.d,
testnewvars.d (new sameCoefficients helper), testpkgdata.d,
testplot.d. All build clean.

Deliberately NOT converted (legacy-path verification suites, trimmed
at step 5 together with the machinery): testrdata.d's on-demand
binding/name tests, testrcall.d's name-binding and name-uniqueness
tests, testshare.d's T2 name-bound comparison.

### Remaining surface

- rdata.d: the legacy on-demand name path itself (7 references) -
  the step-5 deletion target. Nothing outside it calls .name now.
- rcall.d: 2 false positives (doc prose, NamedArg.name field).
- testing: testrcall.d (13), testrdata.d (11), testshare.d (2) -
  deliberate legacy-path tests.
- base/ + cran/ generated wrappers: `.data !is null` argument-set
  checks via the deprecated compat property - needs a gencran.py
  update (emit an isSet-style check) plus regeneration.
- Step 5 deletions (genRName, on-demand binding, .data shim) can now
  be scheduled once the generated wrappers are regenerated.

### Verification status

- Compile-verified: every changed module and test file builds clean
  (ldmd2, LDC 1.39), including full instantiation of the converted
  templates via testtsmoke/testlmobj/testarima/testarray.
- Runtime-verified (all PASS, exit 0): testlmobj (lm.d object entry
  points, subset/weights/no-intercept, DataFrame+subset - all
  assertions held), testarima, testarray (Subarray slicing and
  assignment work at runtime), testplot (myplot.pdf produced),
  testnewvars (10/10), testgenbase, testpkgdata, testdfunc,
  testdataframe, testrdata (83/83), testrcall (33/33), testtsmoke
  (ALL OK), testshare, testbase (byte-identical to baseline), and
  testlm (identical to baseline except the two intended Call-line
  changes: `data = data` instead of the old generated name).

## 15. Generated wrappers moved off the deprecated .data compat property

The generated wrapper trees (base/, cran/) tested `.data !is null`
(the deprecated RData compat property) to decide whether an argument
was set. This session replaced that with a supported API:

1. Added `@property bool isSet()` to RData (betterr/rdata.d): true
   when the RData holds an R object; does not allocate; an RData
   holding R's NULL counts as set (the user explicitly passed NULL).
   The .data compat property's doc now points to isSet and is marked
   scheduled for deletion in step 5.
2. tools/gencran.py: the DECL guards for the "required" and "rdata"
   kinds changed from `if (%s.data !is null)` to `if (%s.isSet)`.
   genbase.py imports gencran.emit_module, so one change covers both
   trees.
3. Regenerated everything from the existing metadata (no
   introspect.R re-run needed):
     python3 tools/genbase.py
     python3 tools/gencran.py tools/vars.json --module cran.newvars --style struct --out cran/newvars.d
     python3 tools/gencran.py cran/urca.json  --module cran.urca  --style struct --out cran/urca.d
     python3 tools/gencran.py cran/dbi.json   --module cran.dbi   --style struct --out cran/dbi.d
     python3 tools/gencran.py cran/duckdb.json --module cran.duckdb --style struct --out cran/duckdb.d
   Verified the regeneration is a PURE guard change: every
   regenerated file is byte-identical to the previous file with
   `.data !is null` -> `.isSet` applied (checked with sed
   transformation + diff across all 36 base modules and 4 cran
   modules). Plain diff misaligns repeated `args ~= dots;` lines;
   the sed-transform check is the rigorous one.
4. The only remaining `.data !is null` in the repo is rdata.d's own
   doc comment. The .data compat property now has ZERO users.

### Verification (all runtime, all pass)

- testgenbase (imports base.all - proves the whole regenerated base
  tree compiles and runs): ALL BASE WRAPPER TESTS PASSED
- testnewvars: ALL GENERATED WRAPPER TESTS PASSED (10/10)
- testpkgdata: ALL PKGDATA TESTS PASSED
- testdfunc: ALL DFUNC TESTS PASSED
- Full regression set after the rdata.d change: testrdata 83/83,
  testrcall 33/33, testtsmoke ALL OK, testlmobj ALL OK, testshare
  exit 0, testarima/testarray/testplot/testdataframe exit 0,
  testbase byte-identical to baseline, testlm identical except the
  two intended Call lines.
- testcran.d does not link (pre-existing: hand-written cran/matrix.d
  needs the Matrix package's shared library); unrelated to this
  change.

### Step 5 scope (now unblocked)

- rdata.d legacy name machinery: genRName, bindName, the .name
  property, the .data compat property, update() (zero callers
  outside rdata.d), the this(Robj, string name) ctor, and the
  pay.sym/pay.name payload fields.
- Legacy-path tests to trim at the same time: testrdata.d's
  on-demand binding/name tests (11 uses), testrcall.d's name
  binding/uniqueness/quadprog-reference tests (13 uses, the only
  genRName and 2-arg-ctor callers left), testshare.d's T2 (2 uses).
- After deletion, RData holds objects exclusively via the preserve
  list; .x and isSet are the supported accessors.

## 16. Migration step 5 complete: legacy name machinery deleted

The RData redesign migration is finished. RData now holds objects
exclusively via the preserve list; no variable names are ever bound
in R by the library.

### Deleted from betterr/rdata.d

- `genRName()` (module-level function)
- the `.name` property (on-demand binding) and private `bindName()`
- the `.data` compat property (replaced by `isSet` in section 15)
- `update()` (re-read through the bound name; zero callers)
- the `this(Robj x, string name)` legacy constructor
- the `pay.sym` / `pay.name` payload fields, the destructor's
  `R_removeVarFromFrame` call, reset()'s name-rebinding block, and
  free()'s name cleanup
- module doc updated; std.utf/std.string imports dropped

### Converted rather than deleted

- `apply(string fn)` / `classInfo()` used `.name` internally
  (`evalR(s ~ "(" ~ name ~ ")")`). They now go through callR with a
  function-local import (avoids a module-level cycle with rcall) and
  return RData instead of a bare Robj - API change, callers use
  `.x`. testdataframe.d updated (`printR(u.classInfo.x)`).
- `free()` kept (public API, zero callers) minus the name logic.
- `R_removeVarFromFrame` remains declared in betterr/r.d (C binding
  layer) but has no users.

### Tests trimmed/converted

- testrdata.d: removed the on-demand binding, name-exists,
  name-removed-at-death, update(), name-rebound, and free-unbinds
  checks; added global-environment-unchanged-after-destruction,
  free()-isSet, and classInfo() checks. 79 checks, 0 failures.
- testrcall.d: reference expressions now use literal vectors
  (`evalR("mean(c(1.0, 2.0, 3.0, 4.0))")` etc.) instead of bound
  names; the name-uniqueness loop became a 5000-call stability
  loop; the quadprog differential uses a literal-matrix reference
  call; `$` extractions via callR. 32 checks, 0 failures.
- testshare.d: T2 (name-bound comparison) removed; T1/T3/T4 kept.

### Docs updated

- docs/rdata-redesign.md: status header now records all steps
  complete; legacy sections kept as history.
- docs/devnotes.md: staleness warning added (it describes the
  pre-redesign architecture); the `.name` interpolation example
  replaced.
- docs/plot.md: examples updated to callR / Plot(x).
- betterr/rcall.d module doc: removed the "unless you ask for
  .name" clause.

### Verification (all runtime, all pass, after the deletions)

testrdata 79/79 ALL PASSED, testrcall 32/32 ALL PASSED, testshare
exit 0, testdataframe exit 0, testtsmoke ALL OK, testlmobj ALL OK,
testgenbase/testnewvars/testpkgdata/testdfunc ALL PASSED, testbase
byte-identical to baseline, testlm identical except the two
intended Call lines, testarima/testarray/testplot exit 0. All 15
suites also build clean.

### Final state

- No code anywhere binds R variable names. Grep for genRName /
  bindName / .update() / .data !is null returns only rdata.d's
  completion note and r.d's unused C declaration.
- The only `.name`-like matches left are R's own as.name/is.name
  wrappers in base/base/programming.d and NamedArg.name (argument
  label, unrelated).
- Remaining known pre-existing issues (documented in sections
  13-14, not migration blockers): testvars.d and testcran.d don't
  build (DataFrame->Matrix mismatch; Matrix package shared library
  link), lm(TS!f y, MTS!f x, options) overload can't instantiate,
  MTS.colnames appends rather than replaces.
