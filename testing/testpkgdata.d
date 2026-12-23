import betterr.r, betterr.rdata, betterr.rcall;
import base.stats;               // generated wrapper: lm
import std.stdio;

int fails = 0;
void check(string what, bool ok) {
  if (ok) writeln("ok:   ", what);
  else { fails++; writeln("FAIL: ", what); }
}

void main() {
  startR();

  /* 1. base datasets package */
  auto cars = packageData("cars", "datasets");
  check("packageData(\"cars\", \"datasets\") is a 50x2 data.frame",
    callR("is.data.frame", arg("", cars)).as!int == 1 &&
    callR("nrow", arg("", cars)).as!int == 50 &&
    callR("ncol", arg("", cars)).as!int == 2);

  /* 2. feed it into the generated lm wrapper */
  auto fit = lm(formula: rwrap(rawCode("dist ~ speed")), data: cars).send;
  auto refFit = callR("lm", [arg("", rawCode("dist ~ speed")), arg("data", rawCode("datasets::cars"))]);
  check("lm on package data matches direct R call",
    callR("isTRUE", arg("", callR("all.equal", [
      arg("", callR("coef", arg("", fit))),
      arg("", callR("coef", arg("", refFit)))
    ]))).as!int == 1);

  /* 3. another package (MASS) - namespace loaded on demand */
  auto boston = packageData("Boston", "MASS");
  check("packageData(\"Boston\", \"MASS\") is a 506-row data.frame",
    callR("is.data.frame", arg("", boston)).as!int == 1 &&
    callR("nrow", arg("", boston)).as!int == 506);

  /* 4. unknown name throws a catchable Exception */
  try {
    packageData("nope", "datasets");
    check("unknown dataset name throws", false);
  } catch (Exception e) {
    check("unknown dataset name throws", true);
    writeln("      (", e.msg, ")");
  }

  /* 5. unknown package throws a catchable Exception */
  try {
    packageData("cars", "noSuchPkg");
    check("unknown package throws", false);
  } catch (Exception e) {
    check("unknown package throws", true);
    writeln("      (", e.msg, ")");
  }

  writeln();
  if (fails == 0) writeln("ALL PKGDATA TESTS PASSED");
  else writeln("FAILURES: ", fails);
  closeR();
}
