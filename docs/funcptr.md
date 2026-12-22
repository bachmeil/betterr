# Passing function pointers around

It is possible to pass data pointers and function pointers to R. Since all
data in R has to be in the form of an Robj, you need to use functions to
do the conversions from pointer to Robj and vice versa. The primary
reason you'd want to do this is if you need to pass a function to be
evaluated by R.

For instance, consider R's optimization routines. If you want to use the
algorithms underlying `optim`, you can access the C functions directly.
If, on the other hand, you want to call `constrOptim` or `nloptr`,
there's no way to do that without providing an objective function (and
possibly a gradient function) that R will call. This is precisely the
case where you want to use a compiled language: the evaluation of the
objective function is potentially expensive, it may be called many times
as the algorithm iterates to convergence, and many solutions may be
needed (think about bootstrapping).

## betterr.dfunc (built in, no external package needed)

The module `betterr/dfunc.d` provides this. It registers its own `.Call`
entry points (`callfunction` / `callfunction2`) with R's embedding DLL
info via `R_registerRoutines(R_getEmbeddingDllInfo(), ...)`, so no
external package is required. Usage:

```d
import betterr.dfunc;

extern(C) Robj rosen(Robj par) {          // extern(C) is required!
  auto v = REAL(par)[0 .. length(par)];
  return robj(100.0*(v[1] - v[0]*v[0])^^2 + (1 - v[0])^^2);
}

auto fn  = dFunction!rosen;               // RData holding an R closure
auto res = callR("nloptr::nloptr",
  arg("x0",     rwrap(rawCode("c(-1.2, 0.9)"))),
  arg("eval_f", fn),
  arg("opts",   rwrap(rawCode("list(algorithm='NLOPT_LN_NELDERMEAD')"))));
```

A context-carrying variant passes a D struct as a data pointer:
`dFunction!f(&ctx)` for `extern(C) Robj f(Robj par, Robj data)`, where
`data` is read inside `f` with `R_ExternalPtrAddr(data)`.

Requires R >= 4.5 (`R_MakeExternalPtrFn` / `R_ExternalPtrAddrFn`) and
`startR()` to have been called first. See the module header in
`betterr/dfunc.d` for caveats (no D exceptions across the callback,
keep D GC data alive, per-call marshalling overhead).

## Historical note: the funcptr package

An earlier version of this functionality relied on the external
[funcptr](https://github.com/bachmeil/r-funcptr) package, which provided
the `callfunction`/`callfunction2` routines from a separately installed
R package. That dependency has been removed - `betterr.dfunc` now
registers the equivalent routines itself. The old test sketch remains in
`testing/testfunptr.d` for reference.

Note that this is not something I've done often, so while the example
works, there's not a lot of documentation. You're on your own if you
don't understand how C function pointers and casting them works.
