/* Warning: This is still experimental. There may be large breaking
 * changes. */
module betterr.ts;
import betterr.rdata;
import betterr.r, betterr.list, betterr.rcall;
import betterr.matrix, betterr.vector;
import std.conv, std.exception, std.math, std.range, std.stdio;
import std.algorithm.comparison: max, min;
import std.algorithm.searching;
import std.array: join;
import std.variant;
import std.sumtype;
import std.conv: text;
import std.traits;

alias MonthlyTS = RegularTS!12;
alias QuarterlyTS = RegularTS!4;

// Used like this
// void foo(T)(T x) if(isTS!T) {}
template isTS(T) {
	static if (is(T == enum)) {
		enum isTS = isTS!(OriginalType!T);
	} else {
		enum isTS = is(T == RegularTS!12) || is(T == RegularTS!4) || is(T == AnnualTS);
	}
}
	
/* TS!f is the single-series type for frequency f: AnnualTS when
 * f == 1, RegularTS!f otherwise. This alias was missing entirely, so
 * nothing in this module could be instantiated; added during the
 * RData migration. */
template TS(long f) {
  static if (f == 1) {
    alias TS = AnnualTS;
  } else {
    alias TS = RegularTS!f;
  }
}

struct RegularTS(long f) {
  RData data;
  double * ptr;
  enum frequency = f;
  alias data this;
  
	private TimePeriod _start;
	private TimePeriod _end;

	long[] start() {
		return _start.array;
	}

	long[] end() {
		return _end.array;
	}

	void start(long[] s) {
		_start.year = s[0];
		_start.minor = s[1];
	}

	void end(long[] e) {
		_end.year = e[0];
		_end.minor = e[1];
	}
  
  /* To access an existing ts object that's already inside R */
  this(string code) {
    this(RData(code));
  }

  /* Migration step 4: constructors take the R object directly
   * instead of interpolating a bound name into a code string. */
  this(RData d) {
    data = d;
    ptr = REAL(data.x);
    _start = TimePeriod(frequency);
    _end = TimePeriod(frequency);
    auto tmpStart = IntVector(callR("as.integer", arg("", callR("start", arg("", data)))));
    auto tmpEnd = IntVector(callR("as.integer", arg("", callR("end", arg("", data)))));
		_start = [tmpStart[0], tmpStart[1]];
		_end = [tmpEnd[0], tmpEnd[1]];
  }

	this(string code, long[] s) {
		this(RData(code), s);
	}

	this(RData d, long[] s) {
		data = callR("ts", [arg("", d),
			arg("start", rawCode("c(" ~ s[0].to!string ~ ", " ~ s[1].to!string ~ ")")),
			arg("frequency", cast(double) frequency)]);
		ptr = REAL(data.x);
		_start = TimePeriod(frequency);
		_end = TimePeriod(frequency);
		_start = s;
		_end = _start + (data.x.length-1);
	}

	/* Anything with an RData member named data */
	this(T)(T v, long[] s)
	if (__traits(hasMember, v, "data") &&
	(is(typeof(__traits(getMember, v, "data")) == RData))) {
		this(v.data, s);
	}

  bool notBefore(long[] x, long[] y) {
    if (x[0] > y[0]) {
      return true;
    } else if ((x[0] == y[0]) && (x[1] >= y[1])) {
      return true;
    } else {
      return false;
    }
  }
  
  bool notBefore(long[] x, TimePeriod y) {
    return notBefore(x, y.array);
  }
  
  bool notBefore(TimePeriod x, long[] y) {
    return notBefore(x.array, y);
  }
  
  bool notBefore(TimePeriod x, TimePeriod y) {
    return notBefore(x.array, y.array);
  }
  
  bool notAfter(long[] x, long[] y) {
    if (x[0] < y[0]) {
      return true;
    } else if ((x[0] == y[0]) && (x[1] <= y[1])) {
      return true;
    } else {
      return false;
    }
  }
  
  bool notAfter(long[] x, TimePeriod y) {
    return notAfter(x, y.array);
  }
  
  bool notAfter(TimePeriod x, long[] y) {
    return notAfter(x.array, y);
  }
  
  bool notAfter(TimePeriod x, TimePeriod y) {
    return notAfter(x.array, y.array);
  }
  
	/* If you want a single date returned as a TS, use the slice operator
	 * with the same value for start and end. */
	double opIndex(long y, long m) {
		enforce(notBefore([y, m], this.start), "Index precedes the start of the TS");
		enforce(notAfter([y, m], this.end), "Index is after the end of the TS");
		return ptr[ [y, m] - this._start ];
	}
	
	/* Since it's a date, the end point is included */
	RegularTS!f opSlice(long[] s, long[] e) {
		enforce(notAfter(s, e), "Start date cannot be after the end date");
		enforce(notBefore(s, this.start), "Start date prior to start of series");
		enforce(notAfter(e, this.end), "End date after start of series");
		return RegularTS!f(callR("window", [arg("", data),
			arg("start", rawCode("c(" ~ s[0].to!string ~ ", " ~ s[1].to!string ~ ")")),
			arg("end", rawCode("c(" ~ e[0].to!string ~ ", " ~ e[1].to!string ~ ")"))]));
	}

	RegularTS!f until(long[] e) {
		return opSlice(this.start, e);
	}
	
	RegularTS!f until(long e0, long e1) {
		return until([e0, e1]);
	}
	
	RegularTS!f starting(long[] s) {
		return opSlice(s, this.end);
	}
	
	RegularTS!f starting(long s0, long s1) {
		return starting([s0, s1]);
	}
  
  RegularTS!f lag(long k) {
    return RegularTS!f(callR("lag", [arg("", data), arg("", cast(double)(-k))]));
  }
  
  RegularTS!f lead(long k) {
    return lag(-k);
  }
  
  RegularTS!f diff(long k) {
    return RegularTS!f(callR("diff", [arg("", data), arg("", cast(double) k)]));
  }
  
  RegularTS!f pctChange(long k) {
    return RegularTS!f(callR("/", [arg("", callR("diff", [arg("", data), arg("", cast(double) k)])),
      arg("", callR("lag", [arg("", data), arg("", cast(double)(-k))]))]));
  }
  
  double[] array() {
		return ptr[0..(_end-_start+1)];
	}
  
  void print(string msg="") {
    if (msg.length > 0) {
      writeln("--------\n", msg, "\n--------");
    }
		writeln("\nStart: ", _start);
		writeln("End: ", _end);
    writeln("Frequency: ", frequency);
    writeln();
    printR(data.x);
  }
}

struct AnnualTS {
  RData data;
  double * ptr;
  int frequency = 1;
  alias data this;
  
	long start;
	long end;
  
  /* To access an existing ts object that's already inside R */
  this(string code) {
    this(RData(code));
  }

  /* Migration step 4: take the R object directly (no name bound). */
  this(RData d) {
    data = d;
    ptr = REAL(data.x);
    auto tmpStart = IntVector(callR("as.integer", arg("", callR("start", arg("", data)))));
    auto tmpEnd = IntVector(callR("as.integer", arg("", callR("end", arg("", data)))));
		start = tmpStart[0];
		end = tmpEnd[0];
  }

	this(string code, long s) {
		this(RData(code), s);
	}

	this(RData d, long s) {
		data = callR("ts", [arg("", d), arg("start", cast(double) s)]);
		ptr = REAL(data.x);
		start = s;
		end = s + data.x.length-1;
	}

	/* Anything with an RData member named data. (A duplicate definition
	 * of this constructor existed here; it made the template ambiguous
	 * whenever instantiated and has been merged into one.) */
	this(T)(T v, long s)
	if (__traits(hasMember, v, "data") &&
	(is(typeof(__traits(getMember, v, "data")) == RData))) {
		this(v.data, s);
	}

	double opIndex(long d) {
		return ptr[d - this.start];
	}

	/* Since it's a date, the end point is included */
	AnnualTS opSlice(long s, long e) {
		return AnnualTS(callR("window", [arg("", data), arg("start", cast(double) s), arg("end", cast(double) e)]));
	}

	AnnualTS until(long e) {
		return AnnualTS(callR("window", [arg("", data), arg("end", cast(double) e)]));
	}

	AnnualTS starting(long s) {
		return AnnualTS(callR("window", [arg("", data), arg("start", cast(double) s)]));
	}

  AnnualTS lag(long k) {
    return AnnualTS(callR("lag", [arg("", data), arg("", cast(double)(-k))]));
  }

  AnnualTS lead(long k) {
    return lag(-k);
  }

  AnnualTS diff(long k) {
    return AnnualTS(callR("diff", [arg("", data), arg("", cast(double) k)]));
  }

  AnnualTS pctChange(long k) {
    return AnnualTS(callR("/", [arg("", callR("diff", [arg("", data), arg("", cast(double) k)])),
      arg("", callR("lag", [arg("", data), arg("", cast(double)(-k))]))]));
  }
  
  double[] array() {
		return ptr[0..(end-start+1)];
	}
  
  void print(string msg="") {
    if (msg.length > 0) {
      writeln("--------\n", msg, "\n--------");
    }
		writeln("\nStart: ", start);
		writeln("End: ", end);
    writeln("Frequency: ", frequency);
    writeln();
    printR(data.x);
  }
}

struct XTS {
  RData data;
  double * ptr;
  int frequency;
  alias data this;
  
  // seq.Date(as.Date("1990-01-01"), as.Date("2025-04-01"), "months")
	
	this(T)(T x) if(isTS!T) {
		data = callR("xts::xts", [arg("", x.data), arg("", callR("as.Date", arg("", x.data)))]);
		ptr = REAL(data.x);
	}

	this(T)(T x, string s, string e, string b) {
		data = callR("xts::xts", [arg("", x.data),
			arg("", rawCode("seq.Date(as.Date('" ~ s ~ "'), as.Date('" ~ e ~ "'), '" ~ b ~ "')"))]);
		ptr = REAL(data.x);
	}

	this(T1, T2)(T1 x, T2 index) {
		data = callR("xts::xts", [arg("", x.data), arg("order.by", index.data)]);
		ptr = REAL(data.x);
	}

  void print(string msg="") {
    if (msg.length > 0) {
      writeln("--------\n", msg, "\n--------");
    }
    // Have to figure this out, but not now
    //~ if(frequency == 1) {
      //~ writeln("\nStart: ", start);
      //~ writeln("End: ", end);
    //~ } else {
      //~ writeln("\nStart: ", _start);
      //~ writeln("End: ", _end);
    //~ }
    writeln("Frequency: ", frequency);
    writeln();
    printR(data.x);
  }
}

struct TimePeriod {
	long year;
	long minor;
	long frequency;
	
	this(long f) {
		frequency = f;
	}
	
	this(long y, long m, long f) {
		year = y;
		minor = m;
		frequency = f;
	}
	
	TimePeriod opBinary(string op: "+")(long k) {
		enforce(k >= 0, "Can only add a positive number to a TimePeriod");
		TimePeriod result;
		long tmp = (minor-1) + k;
		result.year = this.year + (tmp / frequency);
		result.minor = (tmp % frequency) + 1;
		result.frequency = frequency;
		return result;
	}
	
	TimePeriod opBinary(string op: "-")(long k) {
		enforce(k >= 0, "Can only subtract a positive number from a TimePeriod");
		TimePeriod result;
		result.year = this.year - k/frequency;
		result.minor = this.minor - k % frequency;
		if (result.minor < 1) {
			result.minor += frequency;
			result.year -= 1;
		}
		result.frequency = this.frequency;
		return result;
	}
	
	long opBinary(string op: "-")(TimePeriod j) {
		return this.to!long - j.to!long;
	}
	
  long asLong(long[] d) {
    return frequency*(d[0]-1900) + (d[1]-1);
  }

  long opBinaryRight(string op: "-")(long[] d) {
    return asLong(d) - asLong([year, minor]);
  }
  
	long[] array() {
		return [year, minor];
	}

	long opCast(T: long)() {
		return frequency*(year - 1900) + (minor-1);
	}
	
	void opAssign(long[] d) {
		year = d[0];
		minor = d[1];
	}
	
	void opAssign(int[] d) {
		year = d[0];
		minor = d[1];
	}
	
	void opAssign(long d) {
		year = (d/frequency) + 1900;
		minor = (d%frequency) + 1;
	}
}

/* Convenient way to collect multiple time series, pass them around, and
 * print them out. */
struct MultipleTS(long freq) {
	TS!freq[string] series;
	alias series this;
	
	this(TS!freq[string] values) {
		series = values;
	}
	
	MTS!f opIndex(long f=freq)(string[] varnames) {
		NamedArg[] args;
		foreach(varname; varnames) {
			args ~= arg("", series[varname].data);
		}
		auto result = MTS!freq(callR("na.omit", arg("", callR("cbind", args))));
		result.colnames = varnames;
		return result;
	}
	
	MTS!f opIndex(long f=freq)(string[] varnames...) {
		if (varnames.length == 0) {
			return opIndex(series.keys);
		} else {
			return opIndex(varnames);
		}
	}
	
	void opIndexAssign(TS!freq value, string name) {
		series[name] = value;
	}
	
	MTS!freq opCast(T: MTS!freq)() const {
		return opIndex(series.keys);
	}

	void print(string msg="") {
		opIndex!freq(series.keys).print(msg);
	}
}

/* cbind the given series column-wise and drop rows containing NA
 * (migration step 4: the series objects are passed directly instead
 * of interpolating their bound names into a code string). */
private RData combineTS(T)(T values) {
	NamedArg[] args;
	foreach(value; values) {
		args ~= arg("", value.data);
	}
	return callR("na.omit", arg("", callR("cbind", args)));
}

struct MTS(long freq) {
	RData data;
  static if (freq == 1) {
    long start;
    long end;
  } else {
    long[] start;
    long[] end;
  }
  long frequency = freq;
  double * ptr;
  string[] names;
  alias data this;
  
  this(string code) {
    this(RData(code));
  }

  this(RData d) {
    init(d);
  }

  /* Shared initialization, from the R object directly (migration
   * step 4: no name is bound). The casts fix a pre-existing compile
   * error: IntVector elements are int, but start/end are long[]. */
  private void init(RData d) {
    data = d;
    ptr = REAL(data.x);
    frequency = callR("frequency", arg("", data)).as!int;
    auto s = IntVector(callR("as.integer", arg("", callR("start", arg("", data)))));
    auto e = IntVector(callR("as.integer", arg("", callR("end", arg("", data)))));
    static if (freq == 1) {
      start = s[0];
      end = e[0];
    } else {
      start = [cast(long) s[0], cast(long) s[1]];
      end = [cast(long) e[0], cast(long) e[1]];
    }
  }
  
  static if (freq == 1) {
    this(long ncol, long s, long e) {
      string code = "ts(matrix(0.0, nrow=" ~ to!string(e-s+1) ~ ", ncol=" ~ to!string(ncol) ~ "), start=" ~ to!string(s) ~ ")";
      data = RData(code);
      ptr = REAL(data.x);
      start = s;
      end = s;
    }
  }
	
	/* The constructors use the struct's own frequency parameter:
	 * a template parameter could not be inferred through the TS
	 * alias (pre-existing breakage, fixed during the migration). */
	this(TS!freq[string] values) {
		init(combineTS(values));
		this.colnames(values.keys);
	}

	/* Sometimes you don't care about the names. For instance when doing a
	 * regression with control variables. */
	this(TS!freq[] values) {
		string[] varnames;
		foreach(ii, value; values) {
			varnames ~= "V" ~ to!string(ii+1);
		}
		init(combineTS(values));
		this.colnames(varnames);
	}

  this(TS!freq[] values...) {
    this(values);
  }
  
  long asLong(long[2] d) {
    if (frequency != 1) {
      return (d[0]-1900)*frequency+(d[1]-1);
    } else {
      return d[0];
    }
  }
  
  long[2] fromLong(long d) {
    return [(d/frequency)+1900, d%frequency+1];
  }
  
  long asLong(long[] d, long f) {
    if (f != 1) {
      return (d[0]-1900)*f+(d[1]-1);
    } else {
      return d[0];
    }
  }
  
  long[2] fromLong(long d, long f) {
    return [(d/f)+1900, d%f+1];
  }
  
  TS!f opIndex(long f=freq)(string varname) {
		return TS!freq(callR("[", [arg("", data), arg("", missingArg()), arg("", varname)]));
	}

  auto opIndex(long ind) {
		return TS!freq(callR("[", [arg("", data), arg("", missingArg()), arg("", cast(double)(ind+1))]));
	}
	
	// opIndex(string[] varnames)
	// opIndex(string[] varnames...)
  
  // Return a reference to that TS's data
  double[] array(string name) {
		auto index = countUntil!"a == b"(names, name);
		enforce(index >= 0, "Variable name not found");
    static if (freq == 1) {
      long length = end-start+1;
    } else {
      long length = asLong(end, freq) - asLong(start, freq) + 1;
    }
		return ptr[index*length..index*(length+1)];
	}
	
	Matrix mat() {
		return Matrix(callR("as.matrix", arg("", data)));
	}

	void colnames(string[] newnames) {
		string[] quotedNames;
		foreach(n; newnames) {
			names ~= n;
			quotedNames ~= `"` ~ n ~ `"`;
		}
		auto result = callR("colnames<-", [arg("", data), arg("value", rawCode("c(" ~ quotedNames.join(", ") ~ ")"))]);
		data.reset(result.x);
		// Changing the names can change the pointer; refresh it (the old
		// code left ptr stale here - latent bug fixed in the migration).
		ptr = REAL(data.x);
	}
	
	int rows() {
		static if (freq == 1) {
			return to!int(end - start + 1);
		} else {
			return to!int(asLong(end, freq) - asLong(start, freq) + 1);
		}
	}
	
	int cols() {
		return to!int(names.length);
	}
  
  void print(string msg="") {
    if (msg.length > 0) {
      writeln("--------\n", msg, "\n--------");
    }
    writeln("Frequency: ", frequency);
    writeln("\nStart: ", start);
    writeln("End: ", end);
    writeln();
    printR(data.x);
  }
}

struct DateSeq {
	string start;
	string end;
	string by;
	RData data;
	alias data this;
	
	// Sequence of dates
	this(string s, string e, string b) {
		data = RData(i"seq.Date(as.Date('$(s)'), as.Date('$(e)'), '$(b)')".text);
		start = s;
		end = e;
		by = b;
	}
}

//~ MTS!f combine(long f)(TS!f[] series) {
	//~ enforce(series.length > 1, "tsCombine requires multiple time series");
	//~ MTS!f result;
	//~ evalRQ(`..tmp <- ` ~ series[0].data.name);
	//~ foreach(var; series[1..$]) {
		//~ evalRQ(`..tmp <- cbind(..tmp, ` ~ var.data.name ~ `)`);
	//~ }
	//~ evalRQ(`..tmp <- na.omit(..tmp)`);
	//~ evalRQ(`colnames(..tmp) <- paste0("V", 1:ncol(..tmp))`);
	//~ return MTS!f(`..tmp`);
//~ }
		
//~ struct MTSTransform {
	//~ /* This struct will be used to hold info on transformations to make
	 //~ * to the elements of a MTS struct. The purpose is mainly efficiency,
	 //~ * because you need only to specify the dataset, and then one matrix
	 //~ * is allocated, and it's filled one time, using the information about
	 //~ * the transformation. */
	 //~ TSTransform[] data;
	 //~ long start;
	 //~ long end;
	 //~ long nrow;
	 //~ /* You need to set this if you specified a name for the variable
	  //~ * rather than a TS. */
	 //~ MTS sourceData;
	 
	 //~ MTS create() {
		 //~ start = long.min;
		 //~ end = long.max;
		 //~ foreach(var; data) {
			 //~ var.modStart.match!(
				 //~ (long delegate(MTS) s) => start = max(start, s(sourceData)),
				 //~ (long s) => start = max(start, s));
			 //~ var.modEnd.match!(
				 //~ (long delegate(MTS) e) => end = min(end, e(sourceData)),
				 //~ (long e) => end = min(end, e));
		 //~ }
		 //~ auto result = MTS(data.length, start, end);
		 //~ nrow = end - start + 1;
		 //~ foreach(ii, var; data) {
			 //~ auto tmp = result.ptr[ii*nrow..(ii+1)*nrow];
			 //~ var.compute.match!(
				 //~ (DelayedTSTransform f) => f(sourceData, tmp, start, end),
				 //~ (ImmediateTSTransform g) => g(tmp, start, end));
		 //~ }
		 //~ return result;
	 //~ }
//~ }

//~ // This verbose stuff is not something the user should ever need to write out
//~ alias DelayedTSTransform = void delegate(MTS, ref double[], long, long);
//~ alias ImmediateTSTransform = void delegate(ref double[], long, long);
//~ alias TSTransformFunction = SumType!(DelayedTSTransform, ImmediateTSTransform);
//~ alias TSTransformDate = SumType!(long delegate(MTS), long);
//~ struct TSTransform {
	//~ TSTransformFunction compute;
	//~ /* First non-missing observation available for the transformed series */
	//~ TSTransformDate modStart;
	//~ /* Last non-missing observation available for the transformed series */
	//~ TSTransformDate modEnd;
	
	//~ this(T1, T2)(T1 fn, T2 s, T2 e) {
		//~ compute = fn;
		//~ modStart = s;
		//~ modEnd = e;
	//~ }
//~ }

//~ TSTransform Lag(long f)(TS!f var, long k=1) {
	//~ double[] source = var.array;
	//~ long arrayStart = var.longStart;
	//~ long arrayEnd = var.longEnd;
	
	//~ /* Guaranteed all elements from s to e can be computed */
	//~ void compute(ref double[] target, long s, long e) {
		//~ /* s-k is the date of the lag of the first observation after
		 //~ * transformation.
		 //~ * Then we subtract arrayStart to get the index inside source.
		 //~ * Do the same through e+1 (since e+1 is not included). */
		//~ target[0..$] = source[(s-k-arrayStart)..(e+1-k-arrayStart)];
	//~ }
	
	//~ return TSTransform(&compute, arrayStart+k, arrayEnd+k);
//~ }

//~ TSTransform Lag(string varname, long k=1) {
	//~ double[] source;
	//~ long arrayStart;
	//~ long arrayEnd;
	
	//~ /* Guaranteed all elements from s to e can be computed */
	//~ void compute(MTS x, ref double[] target, long s, long e) {
		//~ arrayStart = x.start;
		//~ arrayEnd = x.end;
		//~ source = x.array(varname);
		//~ /* s-k is the date of the lag of the first observation after
		 //~ * transformation.
		 //~ * Then we subtract arrayStart to get the index inside source.
		 //~ * Do the same through e+1 (since e+1 is not included). */
		//~ target[0..$] = source[(s-k-arrayStart)..(e+1-k-arrayStart)];
	//~ }
	
	//~ long modStart(MTS x) {
		//~ return x.start+k;
	//~ }
	
	//~ long modEnd(MTS x) {
		//~ return x.end+k;
	//~ }
	
	//~ return TSTransform(&compute, &modStart, &modEnd);
//~ }

//~ // Last is included
//~ TSTransform[] Lags(long f)(TS!f var, long from, long to) {
	//~ TSTransform[] result;
	//~ foreach(k; from..(to+1)) {
		//~ result ~= Lag(var, k);
	//~ }
	//~ return result;
//~ }

//~ TSTransform[] Lags(long f)(TS!f var, long[] lags) {
	//~ TSTransform[] result;
	//~ foreach(k; lags) {
		//~ result ~= Lag(var, k);
	//~ }
	//~ return result;
//~ }

//~ TSTransform Lead(long f)(TS!f var, long k=1) {
	//~ return Lag(var, -k);
//~ }

//~ TSTransform Lead(string varname, long k=1) {
	//~ return Lag(varname, -k);
//~ }

//~ TSTransform Diff(long f)(TS!f var, long k=1) {
	//~ double[] source = var.array;
	//~ long arrayStart = var.longStart;
	//~ long arrayEnd = var.longEnd;
	
	//~ /* Guaranteed all elements from s to e can be computed */
	//~ void compute(ref double[] target, long s, long e) {
		//~ foreach(d; s..(e+1)) {
			//~ target[d-s] = source[d-arrayStart] - source[d-arrayStart-k];
		//~ }
	//~ }
	
	//~ return TSTransform(&compute, arrayStart+k, arrayEnd);
//~ }

//~ TSTransform Diff(string varname, long k=1) {
	//~ double[] source;
	//~ long arrayStart;
	//~ long arrayEnd;
	
	//~ /* Guaranteed all elements from s to e can be computed */
	//~ void compute(MTS x, ref double[] target, long s, long e) {
		//~ arrayStart = x.start;
		//~ arrayEnd = x.end;
		//~ source = x.array(varname);
		//~ foreach(d; s..(e+1)) {
			//~ target[d-s] = source[d-arrayStart] - source[d-arrayStart-k];
		//~ }
	//~ }
	
	//~ long modStart(MTS x) {
		//~ return x.start+k;
	//~ }
	
	//~ long modEnd(MTS x) {
		//~ return x.end+k;
	//~ }
	
	//~ return TSTransform(&compute, &modStart, &modEnd);
//~ }

//~ TSTransform PctChange(long f)(TS!f var, long k=1) {
	//~ double[] source = var.array;
	//~ long arrayStart = var.longStart;
	//~ long arrayEnd = var.longEnd;
	
	//~ /* Guaranteed all elements from s to e can be computed */
	//~ void compute(ref double[] target, long s, long e) {
		//~ foreach(d; s..(e+1)) {
			//~ target[d-s] = (source[d-arrayStart] - source[d-arrayStart-k])/source[d-arrayStart-k];
		//~ }
	//~ }
	
	//~ return TSTransform(&compute, arrayStart+k, arrayEnd);
//~ }

//~ TSTransform PctChange(string varname, long k=1) {
	//~ double[] source;
	//~ long arrayStart;
	//~ long arrayEnd;
	
	//~ /* Guaranteed all elements from s to e can be computed */
	//~ void compute(MTS x, ref double[] target, long s, long e) {
		//~ arrayStart = x.start;
		//~ arrayEnd = x.end;
		//~ source = x.array(varname);
		//~ foreach(d; s..(e+1)) {
			//~ target[d-s] = (source[d-arrayStart] - source[d-arrayStart-k])/source[d-arrayStart-k];
		//~ }
	//~ }
	
	//~ long modStart(MTS x) {
		//~ return x.start+k;
	//~ }
	
	//~ long modEnd(MTS x) {
		//~ return x.end+k;
	//~ }
	
	//~ return TSTransform(&compute, &modStart, &modEnd);
//~ }

//~ TSTransform LogDiff(long f)(TS!f var, long k=1) {
	//~ double[] source = var.array;
	//~ long arrayStart = var.longStart;
	//~ long arrayEnd = var.longEnd;
	
	//~ /* Guaranteed all elements from s to e can be computed */
	//~ void compute(ref double[] target, long s, long e) {
		//~ foreach(d; s..(e+1)) {
			//~ target[d-s] = log(source[d-arrayStart]) - log(source[d-arrayStart-k]);
		//~ }
	//~ }
	
	//~ return TSTransform(&compute, arrayStart+k, arrayEnd);
//~ }

//~ TSTransform LogDiff(string varname, long k=1) {
	//~ double[] source;
	//~ long arrayStart;
	//~ long arrayEnd;
	
	//~ /* Guaranteed all elements from s to e can be computed */
	//~ void compute(MTS x, ref double[] target, long s, long e) {
		//~ arrayStart = x.start;
		//~ arrayEnd = x.end;
		//~ source = x.array(varname);
		//~ foreach(d; s..(e+1)) {
			//~ target[d-s] = log(source[d-arrayStart]) - log(source[d-arrayStart-k]);
		//~ }
	//~ }
	
	//~ long modStart(MTS x) {
		//~ return x.start+k;
	//~ }
	
	//~ long modEnd(MTS x) {
		//~ return x.end+k;
	//~ }
	
	//~ return TSTransform(&compute, &modStart, &modEnd);
//~ }

//~ TSTransform vectorFunction(alias fn, long f)(TS!f var) {
	//~ double[] source = var.array;
	
	//~ /* Guaranteed all elements from s to e can be computed */
	//~ void compute(ref double[] target, long s, long e) {
		//~ foreach(d; s..(e+1)) {
			//~ target[d-s] = fn(source[d-var.longStart]);
		//~ }
	//~ }
	
	//~ return TSTransform(&compute, var.longStart, var.longEnd);
//~ }

//~ TSTransform vectorFunction(alias fn)(string varname) {
	//~ double[] source;
	//~ long arrayStart;
	
	//~ /* Guaranteed all elements from s to e can be computed */
	//~ void compute(MTS x, ref double[] target, long s, long e) {
		//~ source = x.array(varname);
		//~ arrayStart = x.start;
		//~ foreach(d; s..(e+1)) {
			//~ target[d-s] = fn(source[d-arrayStart]);
		//~ }
	//~ }
	
	//~ long modStart(MTS x) {
		//~ return x.start;
	//~ }
	
	//~ long modEnd(MTS x) {
		//~ return x.end;
	//~ }

	//~ return TSTransform(&compute, &modStart, &modEnd);
//~ }

//~ TSTransform Log(long f)(TS!f var) {
	//~ return vectorFunction!std.math.log(var);
//~ }

//~ TSTransform Log(string varname) {
	//~ return vectorFunction!(std.math.log)(varname);
//~ }

//~ TSTransform Trend(long k=1) {
	//~ void compute(ref double[] target, long s, long e) {
		//~ foreach(ii; 1..(target.length+1)) {
			//~ target[ii] = ii^^k;
		//~ }
	//~ }
	
	//~ return TSTransform(&compute, long.min, long.max);
//~ }

//~ TSTransform[] PolyTrend(long k=1) {
	//~ TSTransform[] result;
	//~ foreach(ii; 1..(k+1)) {
		//~ result ~= Trend(ii);
	//~ }
	//~ return result;
//~ }

/* This stuff will be moved to its own module sometime, but not today. */
struct TSFit(long freq) {
  List fit;
  List summary;
  static if (freq == 1) {
		long start;
		long end;
	} else {
		long[] start;
		long[] end;
	}

	void print(string msg="") {
		if (msg.length > 0) {
			writeln(msg ~ ":");
		}
		printR(fit.x);
	}
  
  Vector coef() {
		auto result = callR("[[", [arg("", fit), arg("", "coefficients")]);
		printR(result.x);
		return Vector(result);
	}
	
	Matrix coefTable() {
		return Matrix(callR("[[", [arg("", summary), arg("", "coefficients")]));
	}
	
	TS!freq residuals() {
		return TS!freq(callR("residuals", arg("", fit)), start);
	}

	TS!freq fittedValues() {
		return TS!freq(callR("fitted", arg("", fit)), start);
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
    return Vector(callR("sqrt", arg("", callR("diag", arg("", callR("sandwich::NeweyWest", arg("", fit)))))));
  }
  
  Matrix nwCoefficients() {
    auto tmp = callR("[[", [arg("", summary), arg("", "coefficients")]);
    auto nw = callR("sqrt", arg("", callR("diag", arg("", callR("sandwich::NeweyWest", arg("", fit))))));
    tmp = callR("[<-", [arg("", tmp), arg("", missingArg()), arg("", cast(int) 2), arg("value", nw)]);
    auto col1 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", cast(int) 1)]);
    auto col2 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", cast(int) 2)]);
    tmp = callR("[<-", [arg("", tmp), arg("", missingArg()), arg("", cast(int) 3),
      arg("value", callR("/", [arg("", col1), arg("", col2)]))]);
    auto tmp2 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", cast(int)(-4))]);
    return Matrix(tmp2);
  }
  
  Matrix whiteCov() {
    return Matrix(callR("sandwich::vcovHC", arg("", fit)));
  }
  
  Matrix whiteCoefficients() {
    auto tmp = callR("[[", [arg("", summary), arg("", "coefficients")]);
    auto nw = callR("sqrt", arg("", callR("diag", arg("", callR("sandwich::vcovHC", arg("", fit))))));
    tmp = callR("[<-", [arg("", tmp), arg("", missingArg()), arg("", cast(int) 2), arg("value", nw)]);
    auto col1 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", cast(int) 1)]);
    auto col2 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", cast(int) 2)]);
    tmp = callR("[<-", [arg("", tmp), arg("", missingArg()), arg("", cast(int) 3),
      arg("value", callR("/", [arg("", col1), arg("", col2)]))]);
    auto tmp2 = callR("[", [arg("", tmp), arg("", missingArg()), arg("", cast(int)(-4))]);
    return Matrix(tmp2);
  }
}

TSFit!f lm(long f)(MTS!f regdata) {
  TSFit!f result;
  auto lhs = callR("[", [arg("", regdata.data), arg("", missingArg()), arg("", cast(int) 1)]);
  auto rhs = callR("[", [arg("", regdata.data), arg("", missingArg()), arg("", cast(int)(-1))]);
  /* The formula needs symbols that resolve to the data. A closure
   * captures them in its execution environment, so no global variable
   * names are bound (migration step 4). The fit keeps working after
   * the closure returns because the formula holds the environment. */
  auto lmFn = rwrap(rawCode("function(lhs, rhs) lm(lhs ~ rhs)"));
  result.fit = List(callR(lmFn.x, [arg("lhs", lhs), arg("rhs", rhs)]));
  result.summary = List(callR("summary", arg("", result.fit)));
  result.start = regdata.start;
  result.end = regdata.end;
  return result;
}

/* Signatures use RegularTS!f/AnnualTS directly rather than the TS
 * alias: a template parameter cannot be inferred through an alias
 * template, so lm(ts, ts2) without an explicit !f never compiled
 * (pre-existing breakage, fixed during the migration). TS!f is the
 * same type, so the API is unchanged. */
TSFit!f lm(long f)(RegularTS!f y, RegularTS!f x) {
  return lm(MTS!f(y, x));
}

TSFit!1 lm(AnnualTS y, AnnualTS x) {
  return lm!1(MTS!1(y, x));
}

// lhs variable goes first
TSFit!f lm(long f)(RegularTS!f[] variables...) {
  return lm(MTS!f(variables));
}

TSFit!1 lm(AnnualTS[] variables...) {
  return lm!1(MTS!1(variables));
}

struct TSFitOptions {
	bool intercept = true;
	long start1;
	long end1;
	long[] startOther;
	long[] endOther;
	Vector * _weights;
	
	void start(long x) {
		start1 = x;
	}
	
	void end(long x) {
		end1 = x;
	}

	void start(long[] x) {
		startOther = x;
	}
	
	void end(long[] x) {
		endOther = x;
	}
	
	void weights(Vector w) {
		assert(w.length > 0, "Cannot pass zero-length Vector to TSFitOptions");
		/* Heap-allocate the copy: taking the address of the by-value
		 * parameter left _weights dangling after return (pre-existing
		 * bug). Vector is a struct, so the old 'w !is null' assert could
		 * never compile and was dropped. Fixed during the migration. */
		_weights = new Vector(w);
	}
	
	Vector weights() {
		return *_weights;
	}
}
alias Opt = TSFitOptions;

TSFit!f lm(long f)(MTS!f regdata, TSFitOptions options) {
	import std.algorithm.comparison: min, max;
	string formula;
	if (options.intercept) {
	  formula =  "lhs ~ rhs";
	} else {
		formula = "lhs ~ rhs - 1";
	}
	BoolVector subset;
	bool hasSubset = false;

	long offset0 = 0;
	long offset1 = 0;
	static if (f == 1) {
		long estimationStart = max(options.start1, regdata.start);
		long estimationEnd = min(options.end1, regdata.end);
		offset0 = estimationStart - regdata.start;
		offset1 = regdata.end - estimationEnd;
	} else {
		long[] estimationStart;
		long[] estimationEnd;
		auto s = options.startOther.asLong(f);
		auto sd = regdata.start.asLong(f);
		if (s > sd) {
			offset0 = s-sd;
			estimationStart = options.startOther;
		} else {
			estimationStart = regdata.start;
		}
		auto e = options.endOther.asLong(f);
		auto ed = regdata.end.asLong(f);
		if ( (e > 0) && (e < ed) ) {
			offset1 = ed - e;
			estimationEnd = options.endOther;
		} else {
			estimationEnd = regdata.end;
		}
	}

	if ( (offset0 != 0) || (offset1 != 0) ) {
		subset = BoolVector(regdata.rows);
		foreach(ii; offset0..regdata.rows-offset1) {
			subset[ii] = 1;
		}
		hasSubset = true;
	}

	auto lhs = callR("[", [arg("", regdata.data), arg("", missingArg()), arg("", cast(int) 1)]);
	auto rhs = callR("[", [arg("", regdata.data), arg("", missingArg()), arg("", cast(int)(-1))]);

	/* Build the fitting closure. The formula's symbols resolve in the
	 * closure's execution environment, so no global variable names are
	 * bound (migration step 4). subset/weights become closure
	 * parameters only when set, matching the old optional-argument
	 * behavior. */
	string params = "lhs, rhs";
	string extras;
	NamedArg[] args;
	args ~= arg("lhs", lhs);
	args ~= arg("rhs", rhs);
	if (hasSubset) {
		params ~= ", subset";
		extras ~= ", subset=subset";
		args ~= arg("subset", subset);
	}
	if (options._weights !is null) {
		params ~= ", weights";
		extras ~= ", weights=weights";
		args ~= arg("weights", options.weights);
	}
	auto lmFn = rwrap(rawCode("function(" ~ params ~ ") lm(" ~ formula ~ extras ~ ")"));

  TSFit!f result;
	result.fit = List(callR(lmFn.x, args));
	result.summary = List(callR("summary", arg("", result.fit)));
  result.start = estimationStart;
  result.end = estimationEnd;
  return result;
}

private long asLong(long[] d, long f) {
	if (d.length == 0) {
		return 0;
	} else {
		return f*(d[0]-1900) + (d[1]-1);
	}
}

TSFit!f lm(long f)(RegularTS!f y, RegularTS!f x, TSFitOptions options) {
	return lm!f(MTS!f(y, x), options);
}

TSFit!1 lm(AnnualTS y, AnnualTS x, TSFitOptions options) {
	return lm!1(MTS!1(y, x), options);
}

/* Pre-existing broken overload: MTS!f(y, x) cannot be constructed
 * when x is already an MTS!f (no such constructor exists), so this
 * can never instantiate. Kept for API compatibility; combining a
 * single series with an MTS needs a cbind-based implementation. */
TSFit!f lm(long f)(TS!f y, MTS!f x, TSFitOptions options) {
	return lm!f(MTS!f(y, x), options);
}



	
	
	
