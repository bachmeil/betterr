import betterr.r, betterr.rdata, betterr.rcall, betterr.vector;
import betterr.list, betterr.matrix, betterr.dataframe;
import std.stdio, std.conv;

/* Tests for the preserve-based RData redesign (docs/rdata-redesign.md).
 * Covers: no global-environment pollution at construction or
 * destruction, preserve-based lifetime across R GC, copy sharing,
 * reset()/free() bookkeeping, generic as(T), apply()/classInfo(),
 * and safe destruction after closeR().
 *
 * Migration step 5 removed the legacy on-demand name binding, so
 * the old name binding/unbinding and update() tests are gone; the
 * global-environment checks below now verify that construction AND
 * destruction leave ls() unchanged. */

int fails = 0;
long checks = 0;

void check(string what, bool ok) {
  checks++;
  if (!ok) {
    fails++;
    writeln("FAIL: ", what);
  } else {
    writeln("ok:   ", what);
  }
}

void main() {
  startR();

  /* 1. Construction binds no name: the global environment is
   * unchanged, and the object nonetheless survives an explicit R
   * garbage collection (it is reachable via the preserve list, not
   * via a name). */
  {
    int before = evalR("length(ls())").scalar!int;
    auto rd = RData(evalR("rnorm(10)"));
    int after = evalR("length(ls())").scalar!int;
    check("construction binds no name in the global environment",
      before == after);
    evalR("gc()"); // force a full GC; rd.x must still be valid
    check("object survives gc() while held (preserve list)",
      Rf_length(rd.x) == 10);
  }

  /* 2. Copy sharing and clean destruction: copies share the
   * payload, so a dying copy must not release anything, and
   * destroying the last reference must leave the global
   * environment unchanged (nothing was ever bound). */
  {
    int before = evalR("length(ls())").scalar!int;
    {
      auto rd = RData(evalR("rnorm(5)"));
      {
        auto copy = rd; // copies share the payload
        check("copy sees the same object", copy.x == rd.x);
      } // copy dies here; rd still alive
      check("object still valid after a copy dies",
        Rf_length(rd.x) == 5);
    } // last reference dies here
    int after = evalR("length(ls())").scalar!int;
    check("destruction leaves the global environment unchanged",
      before == after);
  }

  /* 3. reset(): replacing the held object releases the old one.
   * (The old update() test is gone - update() relied on the deleted
   * name binding.) */
  {
    auto rd = RData(evalR("1:3"));
    Robj oldx = rd.x;
    rd.reset(evalR("40:42"));
    check("reset() swaps in the new object",
      Rf_length(rd.x) == 3 && rd.as!int == 40);
    check("held pointer changed (old object released)", rd.x != oldx);
  }

  /* 5. Generic as(T): scalars and wrapper types with a this(RData)
   * constructor work without rdata.d knowing about them. */
  {
    auto rd = RData(evalR("42"));
    check("as!double", rd.as!double == 42.0);
    check("as!int", rd.as!int == 42);
    auto v = RData(evalR("as.numeric(1:4)")); // double vector - REAL() needs numeric
    auto vec = v.as!Vector;
    check("as!Vector via generic this(RData) dispatch",
      Rf_length(vec.x) == 4 && vec[0] == 1.0);
  }

  /* 6. callR results are preserved without needing names. */
  {
    auto m = callR("mean", arg("x", Vector([1.0, 2.0, 3.0, 4.0])));
    check("callR result readable via as!double", m.as!double == 2.5);
    evalR("gc()");
    check("callR result survives gc()", m.as!double == 2.5);
  }

  /* 7. free() releases immediately. */
  {
    auto rd = RData(evalR("rnorm(3)"));
    rd.free();
    check("free() nulls the object", rd.x is null);
    check("free() marks the RData unset", !rd.isSet);
  }

  /* 7b. apply()/classInfo() go through callR (migration step 5). */
  {
    auto rd = RData(evalR("1:3"));
    auto ci = rd.classInfo;
    check("classInfo() returns the class attribute",
      ci.as!string == "integer");
  }

  /* 9. vector.d functions converted to callR in migration step 4:
   * opBinary, head, tail, matrix(), rowMatrix() (opSlice is covered
   * by testvector.d). */
  {
    auto a = Vector([1.0, 2.0, 3.0]);
    auto b = Vector([10.0, 20.0, 30.0]);
    auto s = a + b;
    check("opBinary + via callR", s[0] == 11.0 && s[2] == 33.0);
    auto d = b - a;
    check("opBinary - via callR", d[0] == 9.0 && d[2] == 27.0);
    auto pr = a * b;
    check("opBinary * via callR", pr[1] == 40.0);
    auto q = b / a;
    check("opBinary / via callR", q[2] == 10.0);
    auto h = head(b, 2);
    check("head via callR", h.rows == 2 && h[0] == 10.0 && h[1] == 20.0);
    auto t = tail(b, 2);
    check("tail via callR", t.rows == 2 && t[0] == 20.0 && t[1] == 30.0);
    auto m = a.matrix();
    check("matrix() via callR", m.rows == 3 && m.cols == 1 && m[2, 0] == 3.0);
    auto rm = a.rowMatrix();
    check("rowMatrix() via callR", rm.rows == 1 && rm.cols == 3 && rm[0, 2] == 3.0);
    auto sl = b[1..3];
    check("opSlice via callR", sl.rows == 2 && sl[0] == 20.0 && sl[1] == 30.0);
  }

  /* 10. list.d and dataframe.d conversions (migration step 4):
   * [[, [[<-, [, names, names<-, missing args, and the DataFrame
   * accessors. */
  {
    auto l = List(0);
    l["name"] = "value";
    l["num"] = 3.5;
    l["int"] = 7;
    l["flag"] = true;
    l["vec"] = Vector([1.0, 2.0]);
    check("List opIndex(string)", l["name"].as!string == "value");
    check("List opIndex assigns double", l["num"].as!double == 3.5);
    check("List opIndex reads back vector", l["vec"].as!Vector[1] == 2.0);
    check("List int stored as double (old literal behavior)",
      callR("typeof", arg("", l["int"])).as!string == "double");
    check("List bool stored as logical",
      callR("typeof", arg("", l["flag"])).as!string == "logical");
    check("List string stored as character",
      callR("typeof", arg("", l["name"])).as!string == "character");
    check("List opIndex(long)", l[0].as!string == "value");
    l[5] = 99.0; // 0-based D index 5 -> R index 6, extends the list
    check("List opIndexAssign(long ind)", l[5].as!double == 99.0);
    auto sl = l[0..2];
    check("List opSlice", callR("length", arg("", sl)).as!int == 2);
    auto lnames = l.names;
    check("List names()", lnames.length >= 5 && lnames[0] == "name");
    auto l2 = l.dup;
    check("List dup() aliases the same object", l2.x == l.x);
    auto l3 = l[["name", "num"]];
    // Quirk preserved from the old code: [[<- by name on the fresh
    // unnamed List(names.length) APPENDS in R (verified against R
    // directly), so the result is 2 NULLs + the 2 named values.
    check("List opIndex(string[]) (append quirk preserved)",
      callR("length", arg("", l3)).as!int == 4 &&
      l3[2].as!string == "value" && l3[3].as!double == 3.5);
    long[] idx = [0, 1]; // typed: an untyped [0, 1] literal is ambiguous
    auto l4 = l[idx];
    check("List opIndex(long[])", callR("length", arg("", l4)).as!int == 2);
  }

  /* 11. missing-argument machinery: m[2, ] built directly. */
  {
    auto m = Matrix([1.0, 2.0, 3.0, 4.0, 5.0, 6.0], 3, 2);
    auto r2 = callR("[", [arg("", m), arg("", 2), arg("", missingArg())]);
    auto rv = Vector(r2);
    check("missingArg: m[2, ] row extraction",
      rv.rows == 2 && rv[0] == 2.0 && rv[1] == 5.0);
  }

  /* 12. DataFrame conversions. */
  {
    auto df = DataFrame(callR("data.frame",
      [arg("a", Vector([1.0, 2.0, 3.0])), arg("b", Vector([4.0, 5.0, 6.0]))]));
    check("DataFrame ncol", df.ncol == 2);
    check("DataFrame nrow", df.nrow == 3);
    check("DataFrame length", df.length == 2);
    check("DataFrame names()", df.names == ["a", "b"]);
    auto colA = df["a"];
    check("DataFrame opIndex(string)",
      colA.rows == 3 && colA[0] == 1.0 && colA[2] == 3.0);
    auto sub = df[["a", "b"]];
    check("DataFrame opIndex(string[]) multi", sub.ncol == 2 && sub.nrow == 3);
    auto sub1 = df[["a"]];
    check("DataFrame opIndex(string[]) single",
      sub1.ncol == 1 && sub1.names == ["a"]);
    auto c1 = df.column(1); // old semantics: ii passed as-is (R 1-based)
    check("DataFrame column(long)",
      c1.rows == 3 && c1[0] == 1.0 && c1[2] == 3.0);
    df.setNames(["x", "y"]);
    check("DataFrame setNames", df.names == ["x", "y"]);
    auto df2 = DataFrame(Vector([7.0, 8.0]));
    check("DataFrame(Vector) constructor", df2.ncol == 1 && df2.nrow == 2);
  }

  /* 13. matrix.d conversions (migration step 4): constructors,
   * opIndex with all index types, row/column helpers, and the free
   * functions. m is 3x2 column-major: col0=[1,2,3], col1=[4,5,6]. */
  {
    auto m = Matrix([1.0, 2.0, 3.0, 4.0, 5.0, 6.0], 3, 2);
    // constructors
    auto mv = Matrix(Vector([1.0, 2.0, 3.0]));
    check("Matrix(Vector) ctor", mv.rows == 3 && mv.cols == 1 && mv[2, 0] == 3.0);
    auto mv2 = Matrix(Vector([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]), 2, 3);
    check("Matrix(Vector, r, c) ctor", mv2.rows == 2 && mv2.cols == 3 && mv2[1, 2] == 6.0);
    // element accessor: the non-template opIndex(long,long) wins for
    // plain integer indices (pre-existing D overload behavior)
    auto e = m[0, 1];
    check("element accessor m[0,1]", e == 4.0);
    // opIndex: SliceIndex via opSlice
    auto sl = m.opSlice!0(0, 2);
    auto sub = m[sl, 0];
    check("opIndex(SliceIndex, long)", sub.rows == 2 && sub.cols == 1 && sub[0, 0] == 1.0 && sub[1, 0] == 2.0);
    // opIndex: Vector index (as.integer conversion; R rows 1,3 -> values 1,3)
    auto vi = m[Vector([1.0, 3.0]), 0];
    check("opIndex(Vector, long)", vi.rows == 2 && vi[0, 0] == 1.0 && vi[1, 0] == 3.0);
    // opIndex: AllElements -> missing arg
    auto all = m[_all, 0];
    check("opIndex(AllElements, long)", all.rows == 3 && all.cols == 1 && all[2, 0] == 3.0);
    // opIndex: long[] index
    long[] ridx = [0, 2];
    auto li = m[ridx, 1];
    check("opIndex(long[], long)", li.rows == 2 && li[0, 0] == 4.0 && li[1, 0] == 6.0);
    // row/column helpers (0-based D -> 1-based R, old semantics)
    auto r0 = m.row(0);
    check("row(0)", r0.rows == 2 && r0[0] == 1.0 && r0[1] == 4.0);
    auto c0 = m.column(0);
    check("column(0)", c0.rows == 3 && c0[0] == 1.0 && c0[2] == 3.0);
    auto cs = m.columns(0, 2);
    check("columns(0,2)", cs.rows == 3 && cs.cols == 2 && cs[2, 1] == 6.0);
    // rowSums etc.
    auto rs = m.rowSums();
    check("rowSums", rs[0] == 5.0 && rs[1] == 7.0 && rs[2] == 9.0);
    auto cs2 = m.colSums();
    check("colSums", cs2[0] == 6.0 && cs2[1] == 15.0);
    auto rm = m.rowMeans();
    check("rowMeans", rm[0] == 2.5 && rm[2] == 4.5);
    auto cm = m.colMeans();
    check("colMeans", cm[0] == 2.0 && cm[1] == 5.0);
    // free functions
    auto eye2 = Matrix([1.0, 0.0, 0.0, 1.0], 2, 2);
    auto mm = matmul(m, eye2);
    check("matmul with identity", mm.rows == 3 && mm.cols == 2 && mm[2, 1] == 6.0);
    auto em = elmul(m, m);
    check("elmul", em[1, 1] == 25.0 && em[0, 0] == 1.0);
    auto pm = plus(m, 1.0);
    check("plus scalar", pm[0, 0] == 2.0);
    auto sm2 = minus(5.0, m);
    check("minus scalar-matrix", sm2[0, 0] == 4.0 && sm2[2, 1] == -1.0);
    auto dm = div(m, 2.0);
    check("div scalar", dm[0, 0] == 0.5);
    auto tm = t(m);
    check("t()", tm.rows == 2 && tm.cols == 3 && tm[0, 1] == 2.0);
    auto sq = Matrix([1.0, 3.0, 2.0, 4.0], 2, 2); // [[1,2],[3,4]]
    // det uses LU decomposition: -2.0000000000000004, so compare with epsilon
    import std.math : abs;
    check("det", abs(det(sq) - (-2.0)) < 1e-12);
    auto si = solve(eye2, sq);
    check("solve", si[0, 0] == 1.0 && si[1, 1] == 4.0);
    auto dg = diag(m);
    check("diag", dg.rows == 2 && dg[0] == 1.0 && dg[1] == 5.0);
    auto kr = kronecker(eye2, eye2);
    check("kronecker", kr.rows == 4 && kr.cols == 4 && kr[0, 0] == 1.0 && kr[3, 3] == 1.0 && kr[0, 1] == 0.0);
    auto cp = crossprod(m);
    check("crossprod", cp.rows == 2 && cp[0, 0] == 14.0 && cp[1, 1] == 77.0);
    auto tcp = tcrossprod(m);
    check("tcrossprod", tcp.rows == 3 && tcp[0, 0] == 17.0);
    auto cb = cbind(m, Vector([7.0, 8.0, 9.0]));
    check("cbind", cb.cols == 3 && cb[0, 2] == 7.0 && cb[2, 2] == 9.0);
    auto rb = rbind(m, Vector([7.0, 8.0]));
    check("rbind", rb.rows == 4 && rb[3, 0] == 7.0 && rb[3, 1] == 8.0);
    auto cb2 = cbind(m, [7.0, 8.0, 9.0]);
    check("cbind double[]", cb2.cols == 3 && cb2[1, 2] == 8.0);
    // SVD / Eigen structs
    auto sv = SVD(eye2);
    check("SVD of identity", sv.d.rows == 2 && sv.d[0] == 1.0 && sv.u.rows == 2);
    auto sym = Matrix([2.0, 1.0, 1.0, 2.0], 2, 2); // [[2,1],[1,2]]
    auto eg = Eigen(sym);
    check("Eigen of [[2,1],[1,2]]", eg.values.rows == 2 && eg.values[0] == 3.0 && eg.values[1] == 1.0);
  }

  writeln("checks: ", checks, ", failures: ", fails);
  if (fails == 0) {
    writeln("ALL RDATA TESTS PASSED");
  }

  /* 8. Destruction after closeR() must not crash (rActive guard).
   * rd below is still alive when closeR() runs; its destructor runs
   * at scope exit after R is down and must skip the R calls. */
  {
    auto rd = RData(evalR("rnorm(3)"));
    closeR();
    writeln("closeR() called with a live RData; leaving scope now");
  } // rd's destructor runs here, after closeR() - must not crash
  writeln("survived destruction after closeR()");
}
