module betterr.dfunc;

/* Passing D functions to R packages that take function arguments.
 *
 * This module is self-contained: it registers its own .Call entry
 * points ('callfunction' and 'callfunction2') with R's embedding DLL
 * info via R_registerRoutines(R_getEmbeddingDllInfo(), ...), the API
 * intended for applications embedding R. No external package is
 * needed (earlier versions used the funcptr package for this).
 * Requires R >= 4.5 (R_MakeExternalPtrFn / R_ExternalPtrAddrFn).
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
 * - startR() must have been called before dFunction (routine
 *   registration needs an initialized R).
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

/* .Call entry points, registered with R below. They replace the
 * funcptr package's routines of the same names: extract the D
 * function pointer from the external pointer and invoke it. */
extern(C) Robj betterrCallFunction(Robj ptr, Robj par) {
  auto f = cast(Robj function(Robj)) R_ExternalPtrAddrFn(ptr);
  return f(par);
}

extern(C) Robj betterrCallFunction2(Robj fnptr, Robj par, Robj data) {
  auto f = cast(Robj function(Robj, Robj)) R_ExternalPtrAddrFn(fnptr);
  return f(par, data);
}

private bool routinesRegistered = false;

/* Registers the .Call entry points with R's embedding DLL info.
 * Must be called after startR(). The routine list is null-terminated;
 * R copies the definitions, and the name strings are static string
 * literals, so the stack array is safe. */
private void registerRoutines() {
  if (routinesRegistered) return;
  R_CallMethodDef[3] defs = [
    R_CallMethodDef("callfunction\0".ptr,
                    cast(DL_FUNC) &betterrCallFunction, 2),
    R_CallMethodDef("callfunction2\0".ptr,
                    cast(DL_FUNC) &betterrCallFunction2, 3),
    R_CallMethodDef(null, null, 0)   // null-terminated list
  ];
  R_registerRoutines(R_getEmbeddingDllInfo(), null,
                     cast(const void*) defs.ptr, null, null);
  routinesRegistered = true;
}

/* Wraps an extern(C) D function `Robj f(Robj par)` as an R closure
 * and returns it as an RData. Pass the result to any R function that
 * takes a function argument (nloptr's eval_f, optim's fn, integrate's
 * f, ...). The R closure calls the D function as f(par). */
RData dFunction(alias f)() {
  registerRoutines();
  extern(C) void function() fp = cast(void function()) &f;
  Robj ptr = R_MakeExternalPtrFn(fp, RNil, RNil);
  auto ptrRD = RData(ptr);  // preserved; no name bound
  // The factory takes the external pointer as an argument and returns
  // a closure capturing it, so the pointer remains reachable via the
  // closure's environment after ptrRD is destroyed at scope exit
  // (migration step 4 - no variable names are bound in R).
  auto factory = rwrap(rawCode(
    "function(p) { force(p); function(par) .Call('callfunction', p, par) }"));
  return callR(factory.x, [arg("", ptrRD)]);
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
  registerRoutines();
  extern(C) void function() fp = cast(void function()) &f;
  Robj fnptr = R_MakeExternalPtrFn(fp, RNil, RNil);
  auto fnRD = RData(fnptr);
  Robj dataptr = R_MakeExternalPtr(cast(void*) ctx, RNil, RNil);
  auto dataRD = RData(dataptr);
  auto factory = rwrap(rawCode(
    "function(f, d) { force(f); force(d); function(par) .Call('callfunction2', f, par, d) }"));
  return callR(factory.x, [arg("", fnRD), arg("", dataRD)]);
}
