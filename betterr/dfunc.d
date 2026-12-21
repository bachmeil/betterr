module betterr.dfunc;

/* Passing D functions to R packages that take function arguments.
 *
 * Uses the funcptr package (https://github.com/bachmeil/r-funcptr),
 * which provides the .Call routines 'callfunction' and 'callfunction2'
 * that invoke a D function through an external pointer. Requires
 * R >= 4.5 (R_MakeExternalPtrFn / R_ExternalPtrAddrFn) and the funcptr
 * package to be installed.
 *
 * Example - a D objective function optimized by nloptr:
 *
 *   extern(C) Robj rosen(Robj par) {          // extern(C) is required!
 *     auto v = REAL(par)[0 .. length(par)];
 *     return robj(100.0*(v[1] - v[0]*v[0])^^2 + (1 - v[0])^^2);
 *   }
 *   auto fn  = dFunction!rosen;               // RData holding an R closure
 *   auto res = callR("nloptr::nloptr",
 *     arg("x0",     rwrap(rawCode("c(-1.2, 0.9)"))),
 *     arg("eval_f", fn),
 *     arg("opts",   rwrap(rawCode("list(algorithm='NLOPT_LN_NELDERMEAD')"))));
 *
 * The returned closure captures the external pointer BY VALUE in its
 * enclosing environment (via local()), so it stays valid after this
 * function returns and after the temporary R bindings are removed.
 * R's GC collects the pointer once the closure itself is unreachable.
 *
 * Caveats:
 * - The D function must be extern(C) (this fixes the argument order).
 * - D exceptions must not escape the callback (they would unwind
 *   through C frames) - report errors with assertR / Rf_error instead.
 * - Any D GC data the callback touches must be kept alive by the
 *   caller for as long as R may call the closure.
 * - Each R call into D pays the .Call + SEXP marshalling overhead;
 *   this pays off for expensive objectives called many times
 *   (optimization, bootstrapping).
 */

import betterr.r, betterr.rdata, betterr.rcall;
import std.exception : enforce;

private bool funcptrReady = false;

/* Loads the funcptr namespace on first use. Throws if it is not
 * installed. Loading (not attaching) is enough: .Call with a string
 * name resolves dynamic symbols of loaded DLLs. */
private void ensureFuncptr() {
  if (funcptrReady) return;
  auto ok = callR("base::requireNamespace", arg("package", "funcptr"));
  enforce(ok.as!bool,
    "dFunction: the funcptr package is required but not installed " ~
    "(see https://github.com/bachmeil/r-funcptr). Check .libPaths() - " ~
    "embedded R (RInside) does not include the site libraries by " ~
    "default; set R_LIBS_SITE or install funcptr into a library on " ~
    "the path");
  funcptrReady = true;
}

/* Wraps an extern(C) D function `Robj f(Robj par)` as an R closure
 * and returns it as an RData. Pass the result to any R function that
 * takes a function argument (nloptr's eval_f, optim's fn, integrate's
 * f, ...). The R closure calls the D function as f(par). */
RData dFunction(alias f)() {
  ensureFuncptr();
  extern(C) void function() fp = cast(void function()) &f;
  Robj ptr = R_MakeExternalPtrFn(fp, RNil, RNil);
  auto ptrRD = RData(ptr, genRName());  // temporary binding, self-protecting
  // The closure captures the pointer by value (p <- name inside
  // local()), so it remains valid after the temporary binding is
  // removed when ptrRD is destroyed at scope exit.
  return rwrap(rawCode("local({ p <- " ~ ptrRD.name ~
    "; function(par) .Call('callfunction', p, par) })"));
}

/* Variant for D functions that need context:
 * `extern(C) Robj f(Robj par, Robj data)`, where `data` is an external
 * pointer to `ctx` (read it inside f with R_ExternalPtrAddr(data)).
 * The R closure calls the D function as f(par, data).
 *
 * `ctx` must stay alive and at a stable address for as long as R may
 * call the closure (the D GC does not move objects, but it can collect
 * them - keep a reference in scope). */
RData dFunction(alias f, T)(T* ctx) {
  ensureFuncptr();
  extern(C) void function() fp = cast(void function()) &f;
  Robj fnptr = R_MakeExternalPtrFn(fp, RNil, RNil);
  auto fnRD = RData(fnptr, genRName());
  Robj dataptr = R_MakeExternalPtr(cast(void*) ctx, RNil, RNil);
  auto dataRD = RData(dataptr, genRName());
  return rwrap(rawCode("local({ f <- " ~ fnRD.name ~ "; d <- " ~ dataRD.name ~
    "; function(par) .Call('callfunction2', f, par, d) })"));
}
