module betterr.dataframe;
import betterr.rdata, betterr.vector;
import betterr.r, betterr.rcall;
import std.array, std.conv, std.file, std.path, std.stdio;

struct DataFrame {
  RData data;
  alias data this;
  
  this(string code) {
    data = RData(code);
  }
  
  /* View constructor: shares the payload with df (migration step 3,
   * see docs/rdata-redesign.md). */
  this(DataFrame df) {
    data = df.data;
  }

  /* View constructor: shares the payload with rd. Also enables
   * as!DataFrame and construction from callR results. */
  this(RData rd) {
    data = rd;
  }
  
  this(Vector v) {
		this(callR("data.frame", arg("", v)));
	}
  
  /* A string returns a vector */
  Vector opIndex(string n) {
    return Vector(callR("[", [arg("", data), arg("", missingArg()), arg("", n)]));
  }

	/* A string array returns a data frame, even if there's only one element.
	 * This is an example of silent conversions in R that drive users nuts.
	 * The static typing of D prevents that from happening, and that's a
	 * good thing. */
  DataFrame opIndex(string[] ns) {
		if (ns.length == 1) {
			auto result = DataFrame(opIndex(ns[0]));
			result.setNames(ns[0]);
			return result;
		} else {
			return DataFrame(callR("[", [arg("", data), arg("", missingArg()), arg("", rawCode(ns.stringArray))]));
		}
  }
  
  Vector column(long ii) {
    return Vector(callR("[", [arg("", data), arg("", missingArg()), arg("", cast(int) ii)]));
  }
  
  Vector row(long ii) {
    return Vector(callR("[", [arg("", data), arg("", cast(int) ii), arg("", missingArg())]));
  }

  Vector column(string name) {
    /* The old code interpolated name into the R code WITHOUT quotes
     * (df[,name] with name as a bare symbol) - likely a latent bug
     * compared to opIndex(string), which quotes. rawCode preserves
     * the exact old behavior; pass a quoted name via opIndex instead. */
    return Vector(callR("[", [arg("", data), arg("", missingArg()), arg("", rawCode(name))]));
  }

	void setNames(string[] names) {
		auto result = callR("names<-", [arg("", data), arg("value", rawCode(names.stringArray))]);
		/* This is a gotcha - R might change the pointer when doing this,
		 * so reset() swaps in the object names<- returns. */
		data.reset(result.x);
	}
	
	long ncol() {
		return callR("ncol", arg("", data)).as!long;
	}
	
	long nrow() {
		return callR("nrow", arg("", data)).as!long;
	}
	
	long length() {
		return callR("length", arg("", data)).as!long;
	}
	
	string[] names() {
		return betterr.r.stringArray(callR("names", arg("", data)).x);
	}
	
	void setNames(string name) {
		setNames([name]);
	}

  void print(string msg="") {
    if (msg != "") { writeln(msg, ":"); }
    printR(data.x);
  }
}

/* What follows was an early attempt at wrapping certain R functionality.
 * I eventually gave up because this wasn't any better than writing the
 * R code directly and then pulling the data into D. I've left it in
 * case I decide to return to it in the future. */
struct DataFile {
	string name;
	bool header = true;
	long skip = 0;
	string sep = ",";
	string naStrings = "NA";
	string commentChar = "";

	DataFrame read() {
    string cmd = "read.csv('" ~ name ~ "'";
    if (header) {
      cmd ~= ", header=TRUE";
    } else {
      cmd ~= ", header=FALSE";
    }
    if (skip > 0) {
      cmd ~= ", skip=" ~ skip.to!string;
    }
    if (sep != ",") {
      cmd ~= ", sep='" ~ sep ~ "'";
    }
    if (naStrings != "NA") {
      cmd ~= ", na.strings='" ~ naStrings ~ "'";
    }
    if (commentChar != "") {
      cmd ~= ", comment.char='" ~ commentChar ~ "'";
    }
    cmd ~= ")";
    writeln(cmd);
    if (extension(name) == ".csv") {
      return DataFrame(cmd);
    } else {
      return DataFrame();
    }
	}
}

string stringArray(string[] arr) {
	return `c("` ~ arr.join(`","`) ~ `")`;
}

struct Cat {
	string file;
	string sep = " ";
	string meta;
	bool append;
	
	private void applyArgs(NamedArg[] args) {
		if (file.length > 0) {
			args ~= arg("file", file);
		}
		args ~= arg("sep", sep);
		if (append) {
			args ~= arg("append", true);
		}
		callR("cat", args);
		if (meta.length > 0) {
			std.file.write("meta-" ~ file, meta);
		}
	}

	/* Raw R code as the first cat() argument (escape hatch). */
	void apply(string code) {
		applyArgs([arg("", rawCode(code))]);
	}
	
	/* Migration step 4: the object is passed directly instead of
	 * interpolating its bound name into a command string. */
	void apply(T)(T x) {
		applyArgs([arg("", x)]);
	}
} 
	
	
	
	
	
	
	
	
	
