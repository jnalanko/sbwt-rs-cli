Here are guidelines for how the code should be written and structured.

- This is a data structure project, so performance is a very high priority. That includes memory (especially memory). Do not cut corners here.
- Macros are to be avoided at all costs. They are only allowed if they are necessary for performance (in a part of the code where performance is critical), or if they remove a large amount of code duplication with no other way to do it without macros. Otherwise they are a symptom of a bad design, and should not be used. Any use of a macro must have a comment justifying why a macro is needed, and you should have a human verify that it's a reasonable justification.
- Never delete comments that explain the intent of something. If some changes you are trying to make are at odds with the comment, STOP and ask a human for what to do.
- Comments should be short and informative. Do not explain long pieces of code in prose. Here are some guidelines: comments explaining functions should be 1 paragraph at most. Don't explain self-explanatory parameters. Comments should explain "why" not "how".
- Backwards compatibility can be broken if a change is very awkward to make otherwise. In such cases, *ask a human* for an opinion.
