# influenza-phylogeny

I'm repackaging and refactoring a course project into a portfolio piece.

Current goals/priorities:
1. Refactoring the existing functions.
2. Preserving the original analytical behavior.
3. Adding unit tests (will go along with 1-2 -- build tests as I go)
4. Documenting dependencies and execution.
5. Producing reproducible outputs.

# Challenges in Progress
- A challenge will be ensuring the visualizations can be refactored past a "Python 3.9 or earlier" dependency that restricted the original project.
- [pyMUSCLE5](https://github.com/althonos/pymuscle5) has reproducibility issues and is only available through GitHub (not pip, conda). The devs suggested [PyFAMSA](https://github.com/althonos/pyfamsa) in the README.
    - I'll need to decide what to do here -- use MUSCLES through my own CLI wrapper, or shift to FAMSA (which is a different method, and thus may have different considerations)
    - I think I'll keep pyMUSCLE5 to keep the original design intact, but have multiple possible aligner tools for flexibility
        - This requires an outside "wrapper", and method-specific helper functions
    - pyMUSCLE5 is also hardcoded to only do protein alignment
    - Implemented pyMUSCLE5 (to keep existing process from original project) with pyFAMSA
    - Also considering adding [`kalign-python`](https://github.com/TimoLassmann/kalign), [abPOA](https://github.com/yangao07/abPOA), `biotite` for it's [`align_multiple()`](https://www.biotite-python.org/latest/apidoc/biotite.sequence.align.align_multiple.html), or [scikit-bio](https://scikit.bio/docs/latest/alignment.html) alignment functions.
        - Current plan is kalign+biotite.
        - Nevermind, Kalign does not work on windows systems. Which is an interesting limitation.

# NOTES
- I'm going to try and have some sort of caching system in place for potentially larger NCBI fetches. I've had so many times where I've had a large data task running, only to hit a "There was an error with item ##,###" and I lost all the previous work since it just quit out. This should reduce some frustration if there are errors, especially as the NCBI API isn't in my control.