module betterr.lm;

import std.array, std.conv, std.exception, std.stdio;
import betterr.r, betterr.rcall;
import betterr.dataframe, betterr.list, betterr.matrix, betterr.rdata, betterr.vector;

/* This is a configuration. Additional options will be added in the
 * future. The data is not stored in here. 
 * We need to handle the many ways data can be sent to lm. 
 * 
 * We use the Subset struct mainly so it can take a single integer or
 * an array of integers as the argument. */
struct LMConfig {
  string lhs;
  string[] rhs;
  bool intercept = true;
  Subset subset;
  
  struct Subset {
		long[] obs;
		alias obs this;
		
		this(long ii) {
			obs = [ii];
		}
		
		this(long[] ii) {
			obs = ii;
		}
		
		/* Following standard D practice, this is exclusive of i2. */
		this(long i1, long i2) {
			foreach(ii; i1..i2) {
				obs ~= ii;
			}
		}
		
		void opAssign(long a) {
			obs = [a];
		}
		
		void opOpAssign(string op)(long ii) {
			if (op == "~") {
				obs ~= ii;
			}
		}

		void opOpAssign(string op)(long[] ii) {
			if (op == "~") {
				obs ~= ii;
			}
		}

		void opOpAssign(string op)(long i1, long i2) {
			if (op == "~") {
				foreach(ii; i1..i2) {
					obs ~= ii;
				}
			}
		}
		
		IntVector vec() {
			return IntVector(obs);
		}			
	}
	
	string rhsFormula() {
		if (rhs.length > 0) {
			import std.string: join;
			return rhs.join("+");
		} else {
			return "";
		}
	}
}

LMFit lm(T1, T2)(T1 y, T2 x) {
	IntVector noSubset;
	return lmObjects(y, x, noSubset, false, true);
}

LMFit lm(T1, T2)(T1 y, T2 x, LMConfig conf) {
	if ( (conf.subset !is null) & (conf.subset.length > 0) ) {
		auto s = conf.subset.vec;
		return lmObjects(y, x, s, true, conf.intercept);
	} else {
		IntVector noSubset;
		return lmObjects(y, x, noSubset, false, conf.intercept);
	}
}

/* Object-based fitting core. The formula's symbols resolve in the
 * closure's execution environment, so no global variable names are
 * bound (migration step 4). subset is only read when hasSubset is
 * true; pass a default-constructed IntVector otherwise. The stored
 * call stays clean (lm(formula = y ~ x)) because lm is called with
 * symbols inside the closure. */
private LMFit lmObjects(T1, T2)(T1 y, T2 x, IntVector subset, bool hasSubset, bool intercept) {
	string params = "y, x";
	string extras;
	NamedArg[] args;
	args ~= arg("y", y);
	args ~= arg("x", x);
	if (hasSubset) {
		params ~= ", ..subset";
		extras ~= ", subset=..subset";
		args ~= arg("..subset", subset);
	}
	string rhs = intercept ? "x" : "x - 1";
	auto lmFn = rwrap(rawCode("function(" ~ params ~ ") lm(y ~ " ~ rhs ~ extras ~ ")"));
	LMFit result;
	result.fit = List(callR(lmFn.x, args));
	result.summary = List(callR("summary", arg("", result.fit)));
	result.intercept = intercept;
	return result;
}

LMFit lm(DataFrame df, LMConfig conf) {
	/* The formula references df's columns by name; they resolve
	 * through the data argument (the data mask), so no global
	 * variable names are bound (migration step 4). data goes
	 * through a closure parameter so the stored call stays clean
	 * instead of inlining the whole data.frame. ..subset is dotted
	 * so a data column cannot realistically shadow it when lm
	 * evaluates subset in the data mask. */
	string formula = conf.lhs ~ " ~ " ~ conf.rhsFormula;
	if (!conf.intercept) {
		formula ~= " - 1";
	}
	if (conf.subset.length > 0) {
		auto s = conf.subset.vec;
		return lmDataFrame(df, formula, s, true, conf.intercept);
	} else {
		IntVector noSubset;
		return lmDataFrame(df, formula, noSubset, false, conf.intercept);
	}
}

private LMFit lmDataFrame(DataFrame df, string formula, IntVector subset, bool hasSubset, bool intercept) {
	string params = "data";
	string extras;
	NamedArg[] args;
	args ~= arg("data", df);
	if (hasSubset) {
		params ~= ", ..subset";
		extras ~= ", subset=..subset";
		args ~= arg("..subset", subset);
	}
	auto lmFn = rwrap(rawCode("function(" ~ params ~ ") lm(" ~ formula ~ ", data=data" ~ extras ~ ")"));
	LMFit result;
	result.fit = List(callR(lmFn.x, args));
	result.summary = List(callR("summary", arg("", result.fit)));
	result.intercept = intercept;
	return result;
}

/* These regressions should work down to this. Arguments are variable
 * names as they appear inside R. This is the deliberate name-based
 * escape hatch: the names must exist in R's global environment, and
 * subset/data are evaluated as R expressions (so they may reference
 * data columns). Every entry point above is name-free (migration
 * step 4). */
LMFit lm(string y, string x, string subset, string data, bool intercept=true) {
	string optional;
	if (subset.length > 0) {
		optional ~= ", subset=" ~ subset;
	}
	if (data.length > 0) {
		optional ~= ", data=" ~ data;
	}
	string rhs = x;
	if (!intercept) {
		rhs ~= "-1";
	}
	string cmd = `lm(` ~ y ~ ` ~ ` ~ rhs ~ optional ~ `)`;
	
	LMFit result;
	result.fit = List(cmd);
	result.summary = List(callR("summary", arg("", result.fit)));
	result.intercept = intercept;
	return result;
}		

/* Restructure a bit. Pass LMConfig struct as an optional argument if
 * you want to set arguments. The current approach is clumsy. */

struct LMFit {
	List fit;
  List summary;
  bool intercept;
  
  double pred(double x) {
		Vector b = beta();
		if (intercept) {
			enforce(b.length == 2, "Wrong number of predictors in call to pred");
			return b[0] + b[1]*x;
		} else {
			enforce(b.length == 1, "Wrong number of predictors in call to pred");
			return b[0]*x;
		}
	}
	
	double pred(Vector x) {
		Vector b = beta();
		double result = 0.0;
		if (intercept) {
			result += b[0];
			foreach(ii; 1..b.length) {
				result += b[ii]*x[ii-1];
			}
			return result;
		} else {
			foreach(ii; 0..b.length) {
				result += b[ii]*x[ii];
			}
			return result;
		}
	}
	
	void print(string msg="") {
		if (msg.length > 0) {
			writeln(msg ~ ":");
		}
		printR(fit.x);
	}
  
  Vector beta() {
		return Vector(fit["coefficients"]);
	}
	
	Matrix coefficients() {
		return Matrix(callR("[[", [arg("", summary), arg("", "coefficients")]));
	}
	
	Vector residuals() {
		return Vector(fit["residuals"]);
	}
	
	Vector fittedValues() {
		return Vector(fit["fitted.values"]);
	}
	
	int dfResidual() {
		return fit["df.residual"].as!int;
	}
	
	List model() {
		return List(callR("[", [arg("", fit), arg("", "model")]));
	}
	
	double sigma() {
		return summary["sigma"].as!double;
	}
	
	double rsq() {
		return summary["r.squared"].as!double;
	}
	
	double adjrsq() {
		return summary["adj.r.squared"].as!double;
	}
	
	double fstat() {
		return summary["fstatistic"].as!double;
	}
	
	List unscaledCov() {
		return List(callR("[", [arg("", summary), arg("", "cov.unscaled")]));
	}
  
  Matrix nwCov() {
    return Matrix(callR("sandwich::NeweyWest", arg("", fit)));
  }
  
  Vector nwStdErrors() {
    auto nw = callR("sandwich::NeweyWest", arg("", fit));
    auto dg = callR("diag", arg("", nw));
    return Vector(callR("sqrt", arg("", dg)));
  }
  
  Matrix nwCoefficients() {
    // Step-by-step equivalent of the old multi-statement R block
    // (migration step 4): tmp <- summary[["coefficients"]];
    // tmp[,2] <- sqrt(diag(NeweyWest(fit))); tmp[,3] <- tmp[,1]/tmp[,2];
    // tmp2 <- tmp[,-4]. No global tmp/tmp2 variables are leaked now.
    auto tmp = callR("[[", [arg("", summary), arg("", "coefficients")]);
    auto nw = callR("sandwich::NeweyWest", arg("", fit));
    auto se = callR("sqrt", arg("", callR("diag", arg("", nw))));
    tmp = callR("[<-", [arg("", tmp), arg("", missingArg()), arg("", 2), arg("value", se)]);
    auto col1 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", 1)]);
    auto col2 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", 2)]);
    auto col3 = callR("/", [arg("", col1), arg("", col2)]);
    tmp = callR("[<-", [arg("", tmp), arg("", missingArg()), arg("", 3), arg("value", col3)]);
    auto tmp2 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", rawCode("-4"))]);
    return Matrix(tmp2);
  }
  
  Matrix whiteCov() {
    return Matrix(callR("sandwich::vcovHC", arg("", fit)));
  }
  
  Matrix whiteCoefficients() {
    // Same pipeline as nwCoefficients but with vcovHC (migration step 4).
    auto tmp = callR("[[", [arg("", summary), arg("", "coefficients")]);
    auto wc = callR("sandwich::vcovHC", arg("", fit));
    auto se = callR("sqrt", arg("", callR("diag", arg("", wc))));
    tmp = callR("[<-", [arg("", tmp), arg("", missingArg()), arg("", 2), arg("value", se)]);
    auto col1 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", 1)]);
    auto col2 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", 2)]);
    auto col3 = callR("/", [arg("", col1), arg("", col2)]);
    tmp = callR("[<-", [arg("", tmp), arg("", missingArg()), arg("", 3), arg("value", col3)]);
    auto tmp2 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", rawCode("-4"))]);
    return Matrix(tmp2);
  }
}

extern(C) {
	void dqrls_(double *x, int *n, int *p, double *y, int *ny,
		     double *tol, double *b, double *rsd, double *qty, int *k, 
		     int *jpvt, double *qraux, double *work);
}

struct RegOutput {
	double[] coef;
	double[] residuals;
	double[] effects;
	int rank;
}

/* This is the FORTRAN function that R uses for OLS, and we can call
 * it directly without creating R objects.
 * 
 * Note that x is overwritten, so we make a copy. If you don't care
 * about that (as might be the case in a simulation) and you want max 
 * performance, comment out the creation of xreg and send x.ptr
 * to dqrls_ instead.
 * 
 * In a simulation setting, you can avoid new allocations by 
 * allocating coef, residuals, effects, pivot, qraux, and work once
 * and then sending their pointers as an argument to the function. */
RegOutput dqrls(Vector y, Matrix x, double tol=1e-07) {
	RegOutput result;
	int n = x.rows.to!int;
	int p = x.cols.to!int;
	int ny = 1;
	result.coef = new double[p];
	result.residuals = new double[n];
	result.effects = new double[n];
	double[] xreg;
	xreg.reserve(n*p);
	foreach(val; x.ptr[0..n*p]) {
		xreg ~= val;
	}
	auto pivot = new int[p];
	auto qraux = new double[p];
	auto work = new double[2*p];
	dqrls_(xreg.ptr, &n, &p, y.ptr, &ny, &tol, result.coef.ptr,
		result.residuals.ptr, result.effects.ptr, &(result.rank),
		pivot.ptr, qraux.ptr, work.ptr);
	return result;
}

/* Low-level routine for estimation you should only use if you really
 * need the performance and if you understand how to work with pointers.
 * If not, use the above function instead. y is a vector. */
RegOutput dqrls(double * yptr, double * xptr, int xrows, int xcols, double tol=1e-07) {
	RegOutput result;
	//~ This is xrows
	//~ int n = x.rows.to!int;
	//~ This is xcols
	//~ int p = x.cols.to!int;
	int ny = 1;
	result.coef = new double[xcols];
	result.residuals = new double[xrows];
	result.effects = new double[xrows];
	double[] xreg;
	xreg.reserve(xrows*xcols);
	//~ x.ptr is now xptr
	//~ foreach(val; x.ptr[0..n*p]) {
		//~ xreg ~= val;
	//~ }
	foreach(val; xptr[0..xrows*xcols]) {
		xreg ~= val;
	}
	auto pivot = new int[xcols];
	auto qraux = new double[xcols];
	auto work = new double[2*xcols];
	dqrls_(xreg.ptr, &xrows, &xcols, yptr, &ny, &tol, result.coef.ptr,
		result.residuals.ptr, result.effects.ptr, &(result.rank),
		pivot.ptr, qraux.ptr, work.ptr);
	return result;
}

