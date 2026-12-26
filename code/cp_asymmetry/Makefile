PY ?= python3
.PHONY: all test figures clean
all: test figures
test:      ## regression tests of every numerical claim in section 7 / appendix E (about 15 s)
	$(PY) run_all_checks.py
figures:   ## regenerate the four new figures (about 35 s)
	$(PY) make_figures.py
clean:
	rm -rf __pycache__ *.pyc
