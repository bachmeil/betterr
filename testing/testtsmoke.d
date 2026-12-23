import betterr.ts, betterr.random, betterr.vector, betterr.matrix, betterr.list, betterr.baser;
import betterr.r, betterr.rdata;
import std.stdio;

/* Compile-only instantiation of the XTS constructors (xts is
 * installed, but keep the runtime test separate and simple). */
void compileOnlyXTS(TS!12 t, DateSeq d) {
    auto x1 = XTS(t);
    auto x2 = XTS(t, "1990-01-01", "2000-01-01", "months");
    auto x3 = XTS(t, d);
}

void main() {
    startR();

    /* RegularTS */
    auto ts = TS!12(rnorm(120), [1990, 4]);
    writeln("TS!12 start=", ts.start, " end=", ts.end);
    assert(ts.start == [1990, 4]);
    assert(ts.end == [2000, 3]);
    auto lagged = ts.lag(2);
    writeln("lag(2) start=", lagged.start, " end=", lagged.end);
    auto leaded = ts.lead(2);
    auto diffed = ts.diff(1);
    auto pct = ts.pctChange(1);
    auto win = ts[[1995, 1]..[2000, 3]];
    writeln("window start=", win.start, " end=", win.end);
    assert(win.start == [1995, 1]);
    auto u = ts.until([2000, 3]);
    auto st = ts.starting([1995, 1]);
    writeln("RegularTS methods OK");

    /* AnnualTS */
    auto ats = TS!1(rnorm(30), 1990);
    writeln("TS!1 start=", ats.start, " end=", ats.end);
    assert(ats.start == 1990);
    assert(ats.end == 2019);
    auto alag = ats.lag(1);
    auto alead = ats.lead(1);
    auto adiff = ats.diff(1);
    auto apct = ats.pctChange(1);
    auto awin = ats[1995..2010];
    writeln("AnnualTS methods OK");

    /* MultipleTS / MTS */
    MultipleTS!12 mts;
    mts["y"] = ts;
    mts["x"] = lagged;
    auto combined = mts[["y", "x"]];
    auto combined2 = mts.opIndex();
    auto m2 = MTS!12(["y": ts, "x": lagged]);
    auto m3 = MTS!12(ts, lagged);
    writeln("MTS rows=", m2.rows, " cols=", m2.cols);
    auto colY = m2["y"];
    writeln("m2[\"y\"] start=", colY.start, " end=", colY.end);
    auto col0 = m2[0];
    auto mat = m2.mat();
    writeln("MultipleTS/MTS OK");

    /* lm + TSFit accessors */
    auto fit = lm!12(m2);
    auto cf = fit.coef();
    auto ct = fit.coefTable();
    auto res = fit.residuals();
    writeln("residuals start=", res.start, " end=", res.end);
    auto fv = fit.fittedValues();
    writeln("dfResidual=", fit.dfResidual);
    auto mod = fit.model();
    writeln("sigma=", fit.sigma, " rsq=", fit.rsq, " adjrsq=", fit.adjrsq, " fstat=", fit.fstat);
    auto uc = fit.unscaledCov();
    auto nw = fit.nwCov();
    auto nws = fit.nwStdErrors();
    auto nwc = fit.nwCoefficients();
    auto wc = fit.whiteCov();
    auto wcf = fit.whiteCoefficients();
    writeln("TSFit accessors OK");

    /* lm with options: subset window */
    TSFitOptions opt;
    opt.start([1995, 1]);
    opt.end([2005, 12]);
    auto fit2 = lm!12(m2, opt);
    writeln("fit2 dfResidual=", fit2.dfResidual, " start=", fit2.start, " end=", fit2.end);

    /* lm with options: weights */
    TSFitOptions opt3;
    opt3.weights(abs(rnorm(m2.rows)));
    auto fit3 = lm!12(m2, opt3);
    writeln("fit3 dfResidual=", fit3.dfResidual);

    /* lm with options: no intercept */
    TSFitOptions opt4;
    opt4.intercept = false;
    auto fit4 = lm!12(m2, opt4);
    writeln("fit4 dfResidual=", fit4.dfResidual);

    /* Annual lm */
    auto m1 = MTS!1(["y": ats, "x": alag]);
    auto afit = lm!1(m1);
    writeln("annual dfResidual=", afit.dfResidual, " rsq=", afit.rsq);
    auto ares = afit.residuals();
    writeln("annual residuals start=", ares.start);

    /* XTS at runtime (xts package installed) */
    auto x = XTS(ts, "1990-04-01", "2000-03-01", "months");
    x.print("xts");

    /* colnames replacement (do last: appends to names, pre-existing quirk) */
    m2.colnames(["a", "b"]);
    writeln("colnames OK");

    closeR();
    writeln("ALL OK");
}
