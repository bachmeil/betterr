import cran.newvars;                  // generated wrappers, struct + .send style
import betterr.vector, betterr.matrix, betterr.r, betterr.rdata, betterr.rcall;
import std.stdio, std.exception;

int fails = 0;
void check(string what, bool ok) {
  if (ok) writeln("ok:   ", what);
  else { fails++; writeln("FAIL: ", what); }
}

void main() {
  startR();
  auto y = Matrix(RData(evalR("matrix(rnorm(400), ncol=2)"), genRName()));

  /* ---- struct style: the target syntax ---- */
  auto est = VAR(y: y, p: 2, ic: "AIC").send;
  check("struct: VAR(y: y, p: 2, ic: \"AIC\").send returns a list",
    evalR("is.list(" ~ est.name ~ ")").scalar!int == 1);

  auto refR = RData(evalR("vars::VAR(" ~ y.name ~ ", p=2, ic='AIC')"), genRName());
  check("struct: coefficients match direct R call",
    evalR("isTRUE(all.equal(" ~ est.name ~ "$coefficients, " ~ refR.name ~ "$coefficients))").scalar!int == 1);

  auto est2 = VAR(y: y).send;
  auto refR2 = RData(evalR("vars::VAR(" ~ y.name ~ ")"), genRName());
  check("struct: omitted args match R defaults",
    evalR("isTRUE(all.equal(" ~ est2.name ~ "$coefficients, " ~ refR2.name ~ "$coefficients))").scalar!int == 1);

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
    evalR("is.list(" ~ est3.name ~ ")").scalar!int == 1);

  // call specs are reusable values
  auto spec = VAR(y: y);
  spec.p = 3;
  auto est4 = spec.send;
  auto refR4 = RData(evalR("vars::VAR(" ~ y.name ~ ", p=3)"), genRName());
  check("struct: spec reuse with field mutation matches R",
    evalR("isTRUE(all.equal(" ~ est4.name ~ "$coefficients, " ~ refR4.name ~ "$coefficients))").scalar!int == 1);

  auto sel = VARselect(y: y, lagMax: 8).send;
  check("struct: VARselect(y: y, lagMax: 8) sent",
    evalR("is.list(" ~ sel.name ~ ")").scalar!int == 1);

  auto at = archTest(x: est).send;
  check("struct: archTest (mangled from arch.test) sent",
    evalR("is.list(" ~ at.name ~ ")").scalar!int == 1);

  // logical sentinel: int field, bool literal converts implicitly
  auto c1 = causality(x: est, boot: true, bootRuns: 50).send;
  check("struct: causality with logical + mangled bootRuns sent",
    evalR("is.list(" ~ c1.name ~ ")").scalar!int == 1);

  // choice-string optional (c("const", "trend", ...) default -> string field)
  auto est5 = VAR(y: y, p: 1, type: "const").send;
  check("struct: type choice string forwarded",
    evalR("is.list(" ~ est5.name ~ ")").scalar!int == 1);

  writeln();
  if (fails == 0) writeln("ALL GENERATED WRAPPER TESTS PASSED");
  else writeln("FAILURES: ", fails);
  closeR();
}
