import betterr.lm, betterr.vector, betterr.random, betterr.dataframe, betterr.r;
import std.stdio;

void main() {
    startR();

    /* Object-based entry points (closure-captured formula) */
    auto y = rnorm(50);
    auto x = rnorm(50);
    auto fit1 = lm(y, x);
    writeln("fit1 dfResidual=", fit1.dfResidual, " rsq=", fit1.rsq);
    assert(fit1.dfResidual == 48);

    /* no intercept */
    LMConfig conf2;
    conf2.intercept = false;
    auto fit2 = lm(y, x, conf2);
    writeln("fit2 dfResidual=", fit2.dfResidual, " beta.length=", fit2.beta.length);
    assert(fit2.dfResidual == 49);
    assert(fit2.beta.length == 1);

    /* with subset (obs 10..40 exclusive) */
    LMConfig conf3;
    conf3.subset = LMConfig.Subset(10L, 40L);
    auto fit3 = lm(y, x, conf3);
    writeln("fit3 dfResidual=", fit3.dfResidual);
    assert(fit3.dfResidual == 28);  // 30 obs - 2 params

    /* DataFrame entry point with subset */
    auto df = DataFile("macrodata.csv");
    df.commentChar = "#";
    auto dataset = df.read();
    LMConfig model = {
        rhs: ["ffr", "inflation", "unrate"],
        lhs: "employment",
        intercept: true
    };
    auto fit4 = lm(dataset, model);
    writeln("fit4 dfResidual=", fit4.dfResidual, " rsq=", fit4.rsq);

    LMConfig modelSub = {
        rhs: ["ffr", "inflation", "unrate"],
        lhs: "employment",
        intercept: true
    };
    modelSub.subset = LMConfig.Subset(2L, 100L);  // R rows 2..99 (1-based)
    auto fit5 = lm(dataset, modelSub);
    writeln("fit5 dfResidual=", fit5.dfResidual);
    assert(fit5.dfResidual == 94);  // 98 obs - 4 params

    /* no intercept via DataFrame */
    LMConfig modelNI = {
        rhs: ["ffr", "inflation", "unrate"],
        lhs: "employment",
        intercept: false
    };
    auto fit6 = lm(dataset, modelNI);
    writeln("fit6 dfResidual=", fit6.dfResidual, " beta.length=", fit6.beta.length);
    assert(fit6.beta.length == 3);

    closeR();
    writeln("ALL OK");
}
