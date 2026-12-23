module cran.vars;
import betterr.r, betterr.list, betterr.matrix, betterr.rdata, betterr.ts, betterr.rcall;
import std.conv;
import std.stdio, std.sumtype;

struct VAR {
  long p = 1;
  string type = "const";
  long lagMax = -1;
  string ic = "AIC";
  
  VAREst fit(Matrix x) {
    /* Migration step 4: the data matrix is passed directly instead
     * of interpolating its bound name into a command string. longs
     * become R doubles, matching the old numeric literals. */
    NamedArg[] args;
    args ~= arg("", x);
    args ~= arg("p", p);
    args ~= arg("type", type);
    if (lagMax > 0) {
      args ~= arg("lag.max", lagMax);
    } 
    args ~= arg("ic", ic);
    return VAREst(callR("vars::VAR", args));
  }
  
  VAREst fit(long f)(MTS!f x) {
    return fit(x.mat);
  }
}

struct VAREst {
	RData output;
	
	this(RData rd) {
		output = rd;
	}
	
	List varresult() {
		return List(callR("$", [arg("", output), arg("", "varresult")]));
	}
	
	Matrix datamat() {
		return Matrix(callR("$", [arg("", output), arg("", "datamat")]));
	}
	
	Matrix y() {
		return Matrix(callR("$", [arg("", output), arg("", "y")]));
	}
	
	string type() {
		return callR("$", [arg("", output), arg("", "type")]).as!string;
	}
	
	int p() {
		return callR("$", [arg("", output), arg("", "p")]).as!int;
	}
	
	int K() {
		return callR("$", [arg("", output), arg("", "K")]).as!int;
	}
	
	int obs() {
		return callR("$", [arg("", output), arg("", "obs")]).as!int;
	}
	
	int totobs() {
		return callR("$", [arg("", output), arg("", "totobs")]).as!int;
	}
	
	MaybeMatrix restrictions() {
		/* Migration step 4: single extraction, no re-evaluation
		 * through a bound name. */
		auto tmp = callR("$", [arg("", output), arg("", "restrictions")]);
		if (Rf_isNull(tmp.x)) {
			return MaybeMatrix(empty);
		} else {
			return MaybeMatrix(Matrix(tmp));
		}
	}	
}

alias MaybeMatrix = SumType!(Empty, Matrix);
private struct Empty {}
private Empty empty;

//~ struct VAREquations {
	//~ LMFit[] equations;
	//~ alias equations this;
	
	//~ this(List varfit) {
		//~ auto tmp = Rf_protect(varfit.name ~ "$varresult");
		//~ foreach(ii; 0..tmp.length) {
		//~ equations ~= LMFit(tmp[ii]);
		//~ }
	//~ }
//~ }
	
	
	
	
	
	
