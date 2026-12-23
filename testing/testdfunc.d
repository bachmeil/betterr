import betterr.r, betterr.rdata, betterr.rcall, betterr.dfunc;
import base.stats;               // generated wrapper: optim
import std.stdio, std.math : abs;

int fails = 0;
void check(string what, bool ok) {
  if (ok) writeln("ok:   ", what);
  else { fails++; writeln("FAIL: ", what); }
}

/* Rosenbrock banana function - minimum 0 at (1, 1) */
extern(C) Robj rosen(Robj par) {
  auto v = REAL(par)[0 .. length(par)];
  return robj(100.0 * (v[1] - v[0] * v[0]) ^^ 2 + (1 - v[0]) ^^ 2);
}

/* Context-carrying objective: minimum 0 at the target point held in
 * a D struct, passed to R as a data pointer */
struct Target { double tx; double ty; }

extern(C) Robj hitTarget(Robj par, Robj data) {
  auto t = cast(Target*) R_ExternalPtrAddr(data);
  auto v = REAL(par)[0 .. length(par)];
  double dx = v[0] - t.tx, dy = v[1] - t.ty;
  return robj(dx * dx + dy * dy);
}

void main() {
  startR();

  /* 1. nloptr calls the D objective through funcptr */
  auto fn = dFunction!rosen;
  auto res = callR("nloptr::nloptr",
    arg("x0",     rwrap(rawCode("c(-1.2, 0.9)"))),
    arg("eval_f", fn),
    arg("opts",   rwrap(rawCode("list(algorithm='NLOPT_LN_NELDERMEAD', maxeval=1000, xtol_rel=1e-12)"))));
  auto sol = callR("$", [arg("", res), arg("", "solution")]);
  double s1 = REAL(sol.x)[0], s2 = REAL(sol.x)[1];
  double obj = callR("$", [arg("", res), arg("", "objective")]).as!double;
  writeln("  nloptr solution: (", s1, ", ", s2, ") objective: ", obj);
  check("nloptr + D objective converges to (1,1)",
    abs(s1 - 1) < 0.01 && abs(s2 - 1) < 0.01 && obj < 1e-6);

  /* 2. the closure stays valid after dFunction returned (temporary
   * bindings removed) - reuse it through optim's generated wrapper */
  auto o = optim(par: rwrap(rawCode("c(-1.2, 0.9)")), fn: fn, method: "Nelder-Mead").send;
  auto opar = callR("$", [arg("", o), arg("", "par")]);
  double o1 = REAL(opar.x)[0], o2 = REAL(opar.x)[1];
  writeln("  optim par: (", o1, ", ", o2, ")");
  check("optim (generated wrapper) + same D closure converges",
    abs(o1 - 1) < 0.01 && abs(o2 - 1) < 0.01);

  /* 3. context-carrying variant: D struct passed as a data pointer */
  Target tgt = Target(3.0, 4.0);
  auto wfn = dFunction!hitTarget(&tgt);
  auto res2 = callR("nloptr::nloptr",
    arg("x0",     rwrap(rawCode("c(0, 0)"))),
    arg("eval_f", wfn),
    arg("opts",   rwrap(rawCode("list(algorithm='NLOPT_LN_NELDERMEAD', maxeval=500, xtol_rel=1e-12)"))));
  auto sol2 = callR("$", [arg("", res2), arg("", "solution")]);
  double t1 = REAL(sol2.x)[0], t2 = REAL(sol2.x)[1];
  writeln("  targeted solution: (", t1, ", ", t2, ")");
  check("data-pointer variant converges to the D struct's target",
    abs(t1 - 3) < 0.01 && abs(t2 - 4) < 0.01);

  writeln();
  if (fails == 0) writeln("ALL DFUNC TESTS PASSED");
  else writeln("FAILURES: ", fails);
  closeR();
}
