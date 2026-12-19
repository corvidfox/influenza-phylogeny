# influenza-phylogeny

I'm repackaging and refactoring a course project into a portfolio piece.

Current goals/priorities:
1. Refactoring the existing functions.
2. Preserving the original analytical behavior.
3. Adding unit tests.
4. Documenting dependencies and execution.
5. Producing reproducible outputs.

# Challenges in Progress
- A challenge will be ensuring the visualizations can be refactored past a "Python 3.9 or earlier" dependency that restricted the original project.
- [pyMUSCLE5](https://github.com/althonos/pymuscle5) has reproducibility issues and is only available through GitHub (not pip, conda). The devs suggested [PyFAMSA](https://github.com/althonos/pyfamsa) in the README.
    - I'll need to decide what to do here -- use MUSCLES through my own CLI wrapper, or shift to FAMSA (which is a different method, and thus may have different considerations)