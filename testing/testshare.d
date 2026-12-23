import betterr.rdata, betterr.rcall, betterr.r, betterr.matrix, betterr.vector;
import std.stdio;

void main() {
    startR();

    /* Test 1: two independent RData wrappers around the same SEXP,
     * no names bound. Does [<- modify in place (b sees 99) or
     * duplicate (b keeps 1)? */
    {
        Robj obj = evalR("matrix(1:4, 2, 2)");
        auto a = RData(obj);
        auto b = RData(obj);
        a.reset(callR("[<-", [arg("", a), arg("", cast(int) 1), arg("", cast(int) 1), arg("value", cast(double) 99)]).x);
        auto elem = callR("[", [arg("", b), arg("", cast(int) 1), arg("", cast(int) 1)]);
        writeln("T1 unbound: b[1,1] = ", elem.as!double, " (1=duplicated, 99=in-place)");
    }

    /* Test 2 (name-bound comparison) was removed at migration
     * step 5: RData no longer binds names. T1 covers the
     * preserve-list-only case. */

    /* Test 3: closure-captured formula - lm(lhs ~ rhs) with no globals */
    {
        auto m = callR("matrix", [arg("", rawCode("rnorm(40)")), arg("", cast(int) 20), arg("", cast(int) 2)]);
        auto lhs = callR("[", [arg("", m), arg("", missingArg()), arg("", cast(int) 1)]);
        auto rhs = callR("[", [arg("", m), arg("", missingArg()), arg("", cast(int)(-1))]);
        auto lmFn = rwrap(rawCode("function(lhs, rhs) lm(lhs ~ rhs)"));
        auto fit = callR(lmFn.x, [arg("lhs", lhs), arg("rhs", rhs)]);
        auto summ = callR("summary", arg("", fit));
        auto r2 = callR("[[", [arg("", summ), arg("", "r.squared")]);
        writeln("T3 closure lm: r.squared = ", r2.as!double);
        auto resid = callR("residuals", arg("", fit));
        writeln("T3 residuals length = ", length(resid.x));
        auto coef = callR("[[", [arg("", fit), arg("", "coefficients")]);
        writeln("T3 coef length = ", length(coef.x));
        /* fit must still work after the closure's frame is gone */
        auto pred = callR("fitted", arg("", fit));
        writeln("T3 fitted length = ", length(pred.x));
    }

    /* Test 4: closure with subset and weights args */
    {
        auto m = callR("matrix", [arg("", rawCode("rnorm(40)")), arg("", cast(int) 20), arg("", cast(int) 2)]);
        auto lhs = callR("[", [arg("", m), arg("", missingArg()), arg("", cast(int) 1)]);
        auto rhs = callR("[", [arg("", m), arg("", missingArg()), arg("", cast(int)(-1))]);
        auto subset = callR("rep", [arg("", rawCode("c(TRUE, FALSE)")), arg("", cast(int) 10)]);
        auto lmFn = rwrap(rawCode("function(lhs, rhs, subset) lm(lhs ~ rhs, subset=subset)"));
        auto fit = callR(lmFn.x, [arg("lhs", lhs), arg("rhs", rhs), arg("subset", subset)]);
        auto nobs = callR("[[", [arg("", fit), arg("", "df.residual")]);
        writeln("T4 subset lm: df.residual = ", nobs.as!int, " (expect 17: 10 obs - 2 params - 1)");
    }

    closeR();
}
