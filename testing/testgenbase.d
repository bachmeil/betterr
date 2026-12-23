import base.all;               // aggregator: proves the whole tree imports cleanly
import betterr.r, betterr.rdata, betterr.rcall;
import std.stdio, std.exception, std.file;

int fails = 0;
void check(string what, bool ok) {
  if (ok) writeln("ok:   ", what);
  else { fails++; writeln("FAIL: ", what); }
}

void main() {
  startR();

  /* base package, math topic: a primitive whose formals were
   * recovered from the Rd usage section */
  auto g = gamma(x: rwrap(5)).send;
  check("base.base.math: gamma(x: rwrap(5)) == 24", g.as!double == 24.0);

  /* truly missing required args still fail - via R's own error,
   * converted to a catchable Exception by callR */
  try {
    gamma().send;
    check("base.base.math: gamma() without x throws", false);
  } catch (Exception e) {
    check("base.base.math: gamma() without x throws", true);
    writeln("      (", e.msg, ")");
  }

  /* character topic */
  auto up = toupper(x: rwrap("abc")).send;
  check("base.base.character: toupper(x: rwrap(\"abc\")) == \"ABC\"",
    up.as!string == "ABC");

  /* dots: base::c(...) via NamedArg[] */
  auto cv = c(dots: [arg("a", 1), arg("b", 2)]).send;
  check("base.base.manip: c(dots: [arg(\"a\",1), arg(\"b\",2)]) builds a named vector",
    callR("length", arg("", cv)).as!int == 2 &&
    callR("sum", arg("", cv)).as!double == 3.0);

  /* stats package */
  auto rn = rnorm(n: rwrap(10), mean: 5).send;
  check("base.stats: rnorm(n: rwrap(10), mean: 5) has length 10",
    callR("length", arg("", rn)).as!int == 10);

  /* relaxed required args: no-default formals that R treats as
   * optional via missing() may be omitted - lm needs only the
   * arguments R itself needs */
  auto fit = lm(formula: rwrap(rawCode("dist ~ speed")),
                data: rwrap(rawCode("cars"))).send;
  auto refFit = callR("lm", [arg("", rawCode("dist ~ speed")), arg("data", rawCode("cars"))]);
  check("base.stats: lm(formula: ..., data: ...) matches direct R call",
    callR("isTRUE", arg("", callR("all.equal", [
      arg("", callR("coef", arg("", fit))),
      arg("", callR("coef", arg("", refFit)))
    ]))).as!int == 1);

  /* utils package */
  auto si = sessionInfo().send;
  check("base.utils: sessionInfo() returns a list",
    callR("is.list", arg("", si)).as!int == 1);

  /* graphics + grDevices: pdf device, module-qualified plot (the name
   * is ambiguous between base.graphics and base.base.hplot), devOff
   * (mangled from dev.off). plot(x) without y works because unset
   * no-default formals are omitted and R handles missing(y). */
  auto pts = RData(evalR("rnorm(10)"));
  pdf(file: rwrap("/tmp/testgenbase_plots.pdf")).send;
  base.graphics.plot(x: pts).send;
  devOff().send;
  check("base.graphics/grDevices: pdf + plot(x) + devOff produce a PDF",
    std.file.exists("/tmp/testgenbase_plots.pdf") && std.file.getSize("/tmp/testgenbase_plots.pdf") > 0);

  /* skip list: functions with native D versions in baser.d must NOT
   * be generated (compile-time checks) */
  static assert(!__traits(compiles, { auto s = sum(); }),
    "sum must not be generated (native in baser.d)");
  static assert(!__traits(compiles, { auto s = mean(); }),
    "mean must not be generated (native in baser.d)");
  static assert(!__traits(compiles, { auto s = abs(); }),
    "abs must not be generated (native in baser.d)");
  check("skip list: sum/mean/abs not generated (static asserts passed)", true);

  writeln();
  if (fails == 0) writeln("ALL BASE WRAPPER TESTS PASSED");
  else writeln("FAILURES: ", fails);
  closeR();
}
