# Writing style for package documentation

Write like the human package authors and avoid text that reads as AI-written. The general rules and "Do not write" apply everywhere. The tutorial voice applies only to the README and vignettes. roxygen documentation and code comments are to the point.

## General (all text)

- Describe the model and functions in the present tense ("accounts for", "returns", "is estimated"). Scope and hedge claims about results ("roughly", "likely", "in most cases"), and say plainly what must not be concluded.
- Put the purpose or condition first: "To model X, ...", "If flow data are unavailable, ...".
- Reuse terms exactly (module, component, modeling function, load per case, shedding load distribution) and never vary them for elegance.
- Typical vocabulary: account for, model X via Y, assume, calibrate, estimate, sensible default, rough estimate, on the order of, in practice. Typical connectors: However, Moreover, For example, Note that.
- Code formatting: functions in backticks with parentheses (`sewer_data()`), arguments in backticks without them (`min_cases`), and package names in backticks (`EpiSewer`).
- Keep the suffix grammar `_observe`, `_assume`, `_calibrate`, `_estimate`, `_none`, and describe new functions in the same way as existing ones of the same type.

## README and vignettes

- Friendly tutor with a scientist's caution. Address the reader as "you" and use an inclusive "we" when walking through code ("We start with the first module", "Now we have everything we need.").
- Explain why a step or default exists, not only how to use it.
- Contractions are fine. Use at most one or two warm interjections per page ("Great, the sampling has completed!", "If you don't have case data: don't worry!").
- Write full sentences of moderate to long length (often 20 to 35 words), built from a main clause plus appended qualifiers (", which ...", ", meaning that ..."). Where it helps, follow with a shorter interpretive sentence ("This means that ...", "This is because ...").
- Use sentence-case headings that name the step ("Loading the package", "Plotting the results"). For each step, give what and why, then the code, the output, and what to look at ("As we see, ...").
- For defaults, state the default, say why it is conservative, and say what not to conclude ("Note that the default is deliberately not `min_cases = 1`. This is because ..."). Use bold only for the one critical warning in a section.
- Write bullets as "- `name`: description" or "- **Concept**: description". End with pointers to the relevant vignettes or function documentation.

## roxygen documentation and code comments

- Match the conventions of the existing roxygen blocks in the package; look at neighboring functions before writing new ones.
- Be concise and factual: no "you" or "we" walk-throughs, no interjections, no motivation or background that belongs in a vignette. Point to the vignette instead.
- Title: a short phrase in sentence case. Description: one or two sentences on what the function does.
- Code comments are short and lowercase (`# cases are optional`) and say why, not what the code obviously does.
- Don't add comments reflecting insights from previous iterations. Comments should explain why code does something, not the history of how we got there. Avoid comments like "Changed this because previous approach had X problem".

## Do not write

- "Not X, but Y" or "X rather than Y" as a recurring device. Use a contrast only when two options genuinely compete.
- Staged reveals and false dichotomies ("What matters most is that X. Not Y.").
- Abstractions as owners or agents ("the tool's value", "this function's strength", "the package proposes"). A function may compute, return or account for something, but judgments belong to "we" or to the evidence.
- Importance signposts ("Here's the thing", "The key insight", "What matters most", "This is where X comes in").
- Rhetorical questions, except at most one per vignette page about the reader's situation, followed by an instruction.
- Fragments and staccato rhythm in prose ("Done!", "No setup needed.", "Flow data? Optional."), mirrored pairs of short sentences, triads used for rhythm, and paragraphs ending in a one-line moral. Terse roxygen fields are fine, but they are still not punchy.
- Colons that deliver a punchline, and semicolons that balance two antithetical clauses. Use colons only before lists, code or definitions.
- Em dashes. Do not just replace them with commas; restructure the sentence instead. Use a separate sentence with a connector, a trailing which-clause, or parentheses for a brief example.
- Trendy metaphors: land, ship, lever, unlock, surface (as a verb), moat, crush, north star, playbook.
- Hype: powerful, seamless, effortless, game-changer, cutting-edge, comprehensive, delve, harness, leverage, streamline, "It is worth noting that". Use "robust" only for a property that has been tested.
- Breezy imperatives and slang: grab, ditch, spin up, "just do X".

## Examples

Vignette. Not this: "Flow data? Optional, but you'll want it. Skip it and your Rt estimates can drift." Write this: "Flow data are not strictly necessary, but we highly recommend providing them. Without flow data, `EpiSewer` assumes a constant flow, which means that changes in dilution, e.g. due to rainfall, cannot be accounted for and may bias the estimated transmission dynamics."

roxygen. Not this: "@param min_cases The minimum number of cases. Handy for calibration, just set it and you're done!" Write this: "@param min_cases Minimum number of daily infections to which the load per case is calibrated. Very small values (close to 1) are not recommended, as the continuous approximations of the infection model break down at extremely low infection numbers."