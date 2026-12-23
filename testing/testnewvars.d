import cran.newvars;                  // generated wrappers, struct + .send style
import betterr.vector, betterr.matrix, betterr.r, betterr.rdata, betterr.rcall;
import std.stdio, std.exception;

int fails = 0;
void check(string what, bool ok) {
  if (ok) writeln("ok:   ", what);
  else { fails++; writeln("FAIL: ", what); }
}

/* Name-free reference comparison (migration step 4): extracts
 * $coefficients from both fits and compares with all.equal. */
bool sameCoefficients(RData a, RData b) {
  auto ca = callR("$", [arg("", a), arg("", "coefficients")]);
  auto cb = callR("$", [arg("", b), arg("", "coefficients")]);
  return callR("isTRUE", arg("", callR("all.equal", [arg("", ca), arg("", cb)]))).as!int == 1;
}

void main() {
  startR();
  auto y = Matrix(RData(evalR("matrix(rnorm(400), ncol=2)")));

  /* ---- struct style: the target syntax ---- */
  auto est = VAR(y: y, p: 2, ic: "AIC").send;
  check("struct: VAR(y: y, p: 2, ic: \"AIC\").send returns a list",
    callR("is.list", arg("", est)).as!int == 1);

  auto refR = callR("vars::VAR", [arg("", y), arg("p", 2), arg("ic", "AIC")]);
  check("struct: coefficients match direct R call",
    sameCoefficients(est, refR));

  auto est2 = VAR(y: y).send;
  auto refR2 = callR("vars::VAR", [arg("", y)]);
  check("struct: omitted args match R defaults",
    sameCoefficients(est2, refR2));

  try {
    auto bad = VAR().send;
    check("struct: missing required y rejected", false);
  } catch (Exception e) {
    check("struct: missing required y rejected", true);
    writeln("      (", e.msg, ")");
  }

  // scalar into an RData-typed parameter goes through rwrap
  auto est3 = VAR(y: y, p: 2, lagMax: rwrap(5)).send;
  check("struct: lagMax via rwrap (mangled from lag.max) accepted",
    callR("is.list", arg("", est3)).as!int == 1);

  // call specs are reusable values
  auto spec = VAR(y: y);
  spec.p = 3;
  auto est4 = spec.send;
  auto refR4 = callR("vars::VAR", [arg("", y), arg("p", 3)]);
  check("struct: spec reuse with field mutation matches R",
    sameCoefficients(est4, refR4));

  auto sel = VARselect(y: y, lagMax: 8).send;
  check("struct: VARselect(y: y, lagMax: 8) sent",
    callR("is.list", arg("", sel)).as!int == 1);

  auto at = archTest(x: est).send;
  check("struct: archTest (mangled from arch.test) sent",
    callR("is.list", arg("", at)).as!int == 1);

  // logical sentinel: int field, bool literal converts implicitly
  auto c1 = causality(x: est, boot: true, bootRuns: 50).send;
  check("struct: causality with logical + mangled bootRuns sent",
    callR("is.list", arg("", c1)).as!int == 1);

  // choice-string optional (c("const", "trend", ...) default -> string field)
  auto est5 = VAR(y: y, p: 1, type: "const").send;
  check("struct: type choice string forwarded",
    callR("is.list", arg("", est5)).as!int == 1);

  writeln();
  if (fails == 0) writeln("ALL GENERATED WRAPPER TESTS PASSED");
  else writeln("FAILURES: ", fails);
  closeR();
}
