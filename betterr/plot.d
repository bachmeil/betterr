/* This module is of limited use. It's a thin wrapper over R code.
 * It's easier to write the R code to do your plotting directly, given
 * all the options you have for plotting. */
module betterr.plot;
import betterr.r;
import betterr.rdata, betterr.rcall;
import std.path, std.stdio;

struct Plot {
	/* Migration step 4: the object to plot is stored directly
	 * instead of its bound name. Note this means the object is
	 * captured at construction time; the old name-based version
	 * plotted whatever the name pointed to at create() time. */
	RData data;
	string type;
	string main;
	string sub;
	string xlab;
	string ylab;
	
	/* Raw R code evaluating to the object to plot (escape hatch). */
	this(string code) {
		data = RData(code);
	}
	
	this(T)(T x) {
		data = x;
	}
	
	void create(string fn) {
		callR("pdf", [arg("", setExtension(fn, "pdf"))]);
		NamedArg[] args;
		args ~= arg("", data);
		if (type.length > 0) {
			args ~= arg("type", type);
		}
		if (main.length > 0) {
			args ~= arg("main", main);
		}
		if (sub.length > 0) {
			args ~= arg("sub", sub);
		}
		if (xlab.length > 0) {
			args ~= arg("xlab", xlab);
		}
		if (ylab.length > 0) {
			args ~= arg("ylab", ylab);
		}
		callR("plot", args);
		callR("dev.off");
	}
}
