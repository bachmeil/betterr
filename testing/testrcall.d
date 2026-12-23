import betterr.rcall, betterr.rdata, betterr.vector, betterr.matrix;
import betterr.r;
import std.stdio, std.conv, std.exception, std.string;

int fails = 0;
long checks = 0;

void check(string what, bool ok) {
  checks++;
  if (!ok) {
    fails++;
    writeln("FAIL: ", what);
  }
}

void checkClose(string what, double a, double b) {
  checks++;
  if (a != b && !(a != a && b != b)) { // equal, or both NaN
    fails++;
    writeln("FAIL: ", what, ": ", a, " vs ", b);
  }
}

void checkThrows(string what, lazy void fn) {
  checks++;
  bool threw = false;
  try {
    fn();
  } catch (Exception e) {
    threw = true;
    writeln("  (expected exception: ", e.msg, ")");
  }
  if (!threw) {
    fails++;
    writeln("FAIL: ", what, ": expected an exception, none was thrown");
  }
}

void main() {
  startR();

  auto v = Vector([1.0, 2.0, 3.0, 4.0]);
  auto vna = Vector([1.0, 2.0, double.nan, 4.0]);

  /* Basic call, result matches the evalR path (the reference uses
   * the same literal vector, so no names are needed - step 5) */
  auto m1 = callR("mean", arg("x", v));
  checkClose("mean(v)", m1.x.scalar!double, 2.5);
  checkClose("mean(v) vs evalR", m1.x.scalar!double, evalR("mean(c(1.0, 2.0, 3.0, 4.0))").scalar!double);

  /* Defaults: omitting na.rm lets R apply its default (FALSE) */
  auto m2 = callR("mean", arg("x", vna));
  check("mean with NA, default na.rm", m2.x.scalar!double != m2.x.scalar!double); // NaN
  auto m3 = callR("mean", arg("x", vna), arg("na.rm", true));
  checkClose("mean with NA, na.rm=true", m3.x.scalar!double, 7.0/3.0);
  checkClose("mean na.rm=true vs evalR", m3.x.scalar!double,
    evalR("mean(c(1.0, 2.0, NA, 4.0), na.rm=TRUE)").scalar!double);

  /* Namespace-qualified names load the package on demand */
  auto m4 = callR("stats::median", arg("x", v));
  checkClose("stats::median", m4.x.scalar!double, 2.5);

  /* Argument type mapping, observed through typeof() */
  check("int -> integer", callR("typeof", arg("x", 5)).x.scalar!string == "integer");
  check("long -> double", callR("typeof", arg("x", 5L)).x.scalar!string == "double");
  check("double -> double", callR("typeof", arg("x", 5.0)).x.scalar!string == "double");
  check("bool -> logical", callR("typeof", arg("x", true)).x.scalar!string == "logical");
  check("string -> character", callR("typeof", arg("x", "hi")).x.scalar!string == "character");
  check("Vector passed through", callR("is.numeric", arg("x", v)).x.scalar!int == 1);

  /* String arguments with hostile characters: the call is built through
   * the C API, so nothing can break out of the string */
  auto nasty = "it's a \"test\", with; special {chars} & <tags> `backticks` $dollars";
  auto nc = callR("nchar", arg("x", nasty));
  checkClose("nchar of nasty string", nc.x.scalar!double, nasty.length);
  auto pasted = callR("paste", arg("a", "hello"), arg("b", "world"), arg("sep", "-"));
  check("paste with named sep", pasted.x.scalar!string == "hello-world");

  /* Raw code arguments */
  auto m5 = callR("mean", arg("x", rawCode("c(1, 2, NA)")), arg("na.rm", true));
  checkClose("rawCode argument", m5.x.scalar!double, 1.5);
  auto m6 = callR("lm", arg("formula", rawCode("y ~ x")),
    arg("data", rawCode("data.frame(y=c(1,2,3), x=c(2,4,6))")));
  check("lm result is a list", callR("is.list", arg("", m6)).as!int == 1);

  /* Robj arguments pass through unchanged */
  Robj robj = evalR("c(10, 20, 30)");
  auto m7 = callR("sum", arg("x", robj));
  checkClose("Robj argument", m7.x.scalar!double, 60.0);

  /* Errors become exceptions, and the process survives them */
  checkThrows("R error inside function", callR("stop", arg("msg", "boom")));
  checkThrows("unknown package", callR("nonexistent_pkg_xyz::foo", arg("x", 1)));
  checkThrows("unknown function", callR("nonexistent_fn_xyz", arg("x", 1)));
  checkThrows("name that is not a function", callR("pi"));
  checkThrows("unused argument", callR("nchar", arg("x", "hi"), arg("bogus", 1)));
  checkThrows("rawCode parse error", callR("identity", arg("x", rawCode("c(1,2,"))));
  checkThrows("rawCode evaluation error", callR("identity", arg("x", rawCode("stop('raw boom')"))));
  writeln("still alive after all the errors");

  /* The result is directly usable from D; no name is bound
   * (migration step 5 removed the name binding) */
  auto m8 = callR("rev", arg("x", v));
  auto rv = Vector(m8);
  checkClose("Vector(result)[0]", rv[0], 4.0);
  checkClose("result as double via as!", callR("sum", arg("x", v)).as!double, 10.0);

  /* Stability under rapid calls. The old name-uniqueness check is
   * gone - no names are bound anymore (migration step 5). */
  int loopFails = 0;
  foreach (i; 0..5000) {
    auto r = callR("identity", arg("x", cast(double) i));
    if (r.x.scalar!double != cast(double) i) {
      loopFails++;
      writeln("FAIL: identity loop at i=", i);
      break;
    }
  }
  check("5000 rapid calls stable", loopFails == 0);

  /* A CRAN package, differential against the evalR string path.
   * The reference call uses the same literal matrices, so no names
   * are needed (migration step 5). */
  auto Dmat = Matrix(RData(evalR("matrix(c(1,0,0,1), nrow=2)")));
  auto dvec = Vector([0.0, 0.0]);
  auto Amat = Matrix(RData(evalR("matrix(c(1,1), nrow=2, ncol=1)")));
  auto bvec = Vector([1.0]);
  auto qp = callR("quadprog::solve.QP", arg("Dmat", Dmat), arg("dvec", dvec),
    arg("Amat", Amat), arg("bvec", bvec));
  auto qpRef = RData(evalR("quadprog::solve.QP(matrix(c(1,0,0,1), nrow=2), " ~
    "c(0,0), matrix(c(1,1), nrow=2, ncol=1), c(1))"));
  auto qpSol = Vector(callR("$", [arg("", qp), arg("", "solution")]));
  auto qpRefSol = Vector(callR("$", [arg("", qpRef), arg("", "solution")]));
  checkClose("solve.QP solution[0]", qpSol[0], qpRefSol[0]);
  checkClose("solve.QP solution[1]", qpSol[1], qpRefSol[1]);
  checkClose("solve.QP solution is (0.5, 0.5)", qpSol[0], 0.5);

  /* Stress: protection stack must stay balanced */
  foreach (i; 0..100000) {
    auto r = callR("identity", arg("x", 1.5));
  }
  auto after = callR("mean", arg("x", v));
  checkClose("still correct after 100k calls", after.x.scalar!double, 2.5);
  evalR("invisible(gc())");
  auto after2 = callR("mean", arg("x", v));
  checkClose("still correct after gc()", after2.x.scalar!double, 2.5);

  writeln("checks: ", checks, ", failures: ", fails);
  if (fails == 0) writeln("ALL RCALL TESTS PASSED");
  closeR();
}
