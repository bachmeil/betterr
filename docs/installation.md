# Installation

You need the following:

- Linux. It should be straightforward to get it working on other OSes, but I only use Linux, so someone else needs to do the work if they want support for any other platform. WSL works fine if you're using Windows. (Windows support exists but is untested - see the project log.)
- R (version 4.5 or later, for the external-pointer function API used by `betterr.dfunc`). No additional R packages are required: betterr links directly against the R shared library and embeds R itself.
- The betterr D modules.
