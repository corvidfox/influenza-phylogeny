# influenza-phylogeny

I'm repackaging and refactoring a course project into a portfolio piece.

Current goals/priorities:
1. Refactoring the existing functions.
2. Preserving the original analytical behavior.
3. Adding unit tests (will go along with 1-2 -- build tests as I go)
4. Documenting dependencies and execution.
5. Producing reproducible outputs.

# Challenges in Progress
- Phylogenic mapping tools for python have changed since my original implementation
    - There is now ete4, which does not have the restrictions of ete3 (yay!)
    - Phase 1: phylo/construction
    - phase 2: phylo/io
    - phase 3: phylo/annotation
    - phase 4: visualization/trees

# NOTES
- I now have a basic vignette -- I'll need to update this as I go
- I'll need to revisit the file structure again in my last pass, and make sure the repo is well organized (as much as is possible)
- I have a personal notes document where I have some highlights I might discuss in my reflections/write-up
