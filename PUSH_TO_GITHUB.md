# Pushing this revision to GitHub

The live repository (`vishal1601-2005/Entropy-walls-LVS`) still holds the older layout (`paper/main.tex`, `entropy_walls_revised.tex`, `numbers*.tex`, ...).
This tree replaces `paper/` and `code/`. Do it on a branch, so the old state stays in the history and in a tag.

```bash
git clone https://github.com/vishal1601-2005/Entropy-walls-LVS.git
cd Entropy-walls-LVS
git tag v2-previous            # mark the old state
git checkout -b dark-radiation-budget
git rm -r -q paper code        # old tree
# copy the new tree over (run from the folder that contains this file's parent):
cp -r /path/to/Entropy-walls-LVS_v3_5/* .
git add -A
git commit -m "v3.5: dark-radiation budget paper (retitled), new scripts, JCAP/arXiv-ready source"
git push -u origin dark-radiation-budget
# open a pull request on GitHub, merge it, then:
git checkout main && git pull
git tag -a v3.5 -m "Dark-radiation budget, version submitted to arXiv/JCAP"
git push origin v3.5
```

Then, on GitHub: **Releases -> Draft a new release -> tag v3.5 -> Publish**.
To get a DOI (JCAP encourages citing software with a persistent identifier): enable the repository at https://zenodo.org/account/settings/github/ *before* publishing the release; Zenodo archives the release and issues a DOI. Add that DOI to the `code` entry of the bibliography and to `CITATION.cff`.
Check that `paper/entropy_walls_v3.pdf` renders on GitHub and that the README links work.
