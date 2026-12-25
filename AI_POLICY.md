# AI Policy

In this document, "AI" refers to generative AI tools, such as large language
models (LLMs). These tools can write, edit, and review code, make images, or
write text that reads like human communication.

gdock has one maintainer, who writes as "I" below. This policy applies to all
contributors, the maintainer included. It applies to all parts of this
repository: the core crate, the Python and WebAssembly bindings, the website,
and the documentation.

## Responsibility

You are responsible for all the code that you submit to gdock. This is true
for code that you wrote and for code that an AI tool generated.

You must understand the code that you submit, and the related code that is
already in gdock. You must be able to explain your contribution without the
help of an AI tool. I do not accept a patch that its author cannot explain.

This is the main rule of this policy. A tool wrote the first draft, or a
person did; either way, a person answers for the result. I do not count the
lines that a tool wrote.

## The Codeberg rule

gdock is hosted on [Codeberg](https://codeberg.org/rvhonorato/gdock). The
[Codeberg Terms of Use](https://codeberg.org/Codeberg/org/src/branch/main/TermsOfUse.md)
(§ 2 (1) 7) do not permit projects that mostly consist of code written by
generative AI tools. The reasons are the unclear copyright status of such code
and the few safeguards against harmful code. The rule applies to the code of
the project as a whole, not to one patch.

I answer for the balance of this repository under that rule. If the balance
ever moves outside it, the answer is to say so and to move the project, not to
hide the AI use.

## Disclosure

You must tell me in the pull request if you used AI to help you. If you did,
give this information:

- The tools that you used.
- How you used them.
- Which code or text is AI-generated.

Disclosed AI use is acceptable. Hidden AI use is not.

## Code Quality

gdock is scientific software. A change that looks correct can still give
incorrect docking results. Thus, each contribution must include tests and must
pass the checks in [CONTRIBUTING.md](CONTRIBUTING.md).

Read your contribution line by line before you send it. Do not use my review
as your first one.

## Copyright

All code in gdock is released under the
[BSD Zero Clause License](LICENSE) (0BSD). When you contribute, you release
your code under the same license. Thus, you must have the right to release
all the code that you submit under 0BSD.

AI-generated code can infringe copyright. It is your responsibility to make
sure that your contribution does not. I can reject any pull request,
AI-generated or not, if its copyright status is not clear.

## Communication

This section is not negotiable. I accept AI use in code; I do not accept it in
the words that you send me.

Do not let AI speak for you when you write to me. This applies to issues, pull
request descriptions, review replies, and discussions. Write them yourself.

I dismiss, with no answer and no further review, any issue, pull request text
or comment that I suspect an AI wrote. I decide that by reading it, and I do
not discuss the decision.

This holds whatever the contribution is worth. If the code is excellent and the
words around it are not yours, I close the issue or the pull request anyway.
Human contact comes first, and I would rather lose the patch than read a
machine. If it happens to your text, write to me again in your own words.

You can use AI to translate your own words, or to correct their grammar.
Human-to-human communication is necessary for an open source community.

## AI Agents

An agent can write code, tests and documentation in a working tree. A human
must read that work, run the checks, and submit it, as the "Responsibility"
section requires.

An agent must not open issues or pull requests, and must not post comments.
It must not present itself as a human.

See [AGENTS.md](AGENTS.md) for the instructions that I give to AI agents.

## Enforcement

I decide each case on its own merits, and I tell you why. This policy states
what I expect; it is not a list of automatic rejections. The one exception is
the "Communication" section, where the dismissal is automatic.

## Other Resources

These resources are not part of this policy. They can help you understand the
problems that AI contributions cause:

- [LLVM AI Tool Use Policy](https://llvm.org/docs/AIToolPolicy.html)
- [melissawm/open-source-ai-contribution-policies](https://github.com/melissawm/open-source-ai-contribution-policies)
- [Community considerations around AI (Scientific Python)](https://blog.scientific-python.org/scientific-python/community-considerations-around-ai/)
- [Protecting our FLOSS commons from LLMs (Codeberg)](https://blog.codeberg.org/protecting-our-floss-commons-from-llms.html)

## Acknowledgements

This policy is based on the
[AI policy of pdb-tools](https://github.com/haddocking/pdb-tools/blob/master/AI_POLICY.md),
which credits the SciPy and NumPy policies. It also follows the Codeberg Terms
of Use.
