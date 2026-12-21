# Why this project is not obsolete

Some would say this project is a pointless relic of a
now distant past where we wrote code by hand. If you are of that
view, and you ask an LLM to write all your code for you, and you don't
see a reason to even read it, this post is not intended for you.

Here's the quick version of why I think programming libraries still matter:

- We created programming languages for a reason. They give us a precise way to communicate what we want. I can generally express and reason about what I want more easily when I do it using programming language.
- If you can write out in English what you want and then you get a flawless implementation from an LLM, you're compensating for a missing library. You're burning tokens due to limitations of your programming language. That's not usually the code I write.
- Extensive experience with a wide range of LLMs tells me that even in December 2026 there is still a need to read the code. If you want to port a function from one language to another, sure, there's no longer a reason to read that code. That's because the LLM *knows what you want* and the existing implementation *facilitates extensive testing*. It's be hard to screw that up. If you're writing code to support your research, you're not so lucky. You still need to read the code because you're responsible for anything you submit to a journal. These days you have the luxury of choosing a language that's fun to read. My preference is to read D code.
- While I don't want to read or write array index offsets on the inside of a for loop, and I won't miss that at all, I plan to continue writing out the "big picture" of the program because I still want to write and read some code. Some parts of programming are fun, and anyone telling me to give it all to an LLM can stick it.

If this project would have been useful to you in 2016, it's useful to you in 2026. I don't let social media influencers do my thinking for me.
