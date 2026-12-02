.DEFAULT_GOAL := paper.pdf
PYTHON ?= python3
export SOURCE_DATE_EPOCH := 1796083200
export FORCE_SOURCE_DATE := 1
export TZ := UTC
TEXBUILD := build/tex
TEXFLAGS := -interaction=nonstopmode -file-line-error -halt-on-error -output-directory=$(TEXBUILD)
ARCHIVE := cubic-nest-source.zip
SOURCES := Makefile README.md bundle.py paper.tex phase-figure.tex references.bib \
           verification/certificate.py verification/disks.tsv \
           verification/figure.py verification/positive_delta.py verification/rational.py \
           verification/requirements.txt

.DELETE_ON_ERROR:
.PHONY: all check certificate figure bundle clean

all: paper.pdf

paper.pdf: paper.tex references.bib phase-figure.tex Makefile
	mkdir -p $(TEXBUILD)
	pdflatex $(TEXFLAGS) paper.tex > $(TEXBUILD)/pass1.stdout
	bibtex $(TEXBUILD)/paper > $(TEXBUILD)/bibtex.stdout
	pdflatex $(TEXFLAGS) paper.tex > $(TEXBUILD)/pass2.stdout
	pdflatex $(TEXFLAGS) paper.tex > $(TEXBUILD)/pass3.stdout
	cp $(TEXBUILD)/paper.pdf $@

certificate: verification/certificate.py verification/disks.tsv
	$(PYTHON) -I -S -B -O verification/certificate.py --regenerate

check: phase-figure.tex certificate
	$(PYTHON) -B -O verification/rational.py
	$(PYTHON) -B -O verification/positive_delta.py
	$(PYTHON) -B -O verification/figure.py

figure: phase-figure.tex

ifneq ($(wildcard verification/figure.py),)
phase-figure.tex: verification/figure.py
	$(PYTHON) -B verification/figure.py --write
endif

bundle: $(ARCHIVE) SHA256SUMS

$(ARCHIVE) SHA256SUMS &: $(SOURCES)
	$(PYTHON) -B bundle.py $(SOURCES)

clean:
	$(RM) -r $(TEXBUILD)
	$(RM) paper.pdf $(ARCHIVE) SHA256SUMS
