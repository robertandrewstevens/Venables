.SUFFIXES: .tex .pdf .Rnw .R

MAIN = 01
RNWINCLUDES = 01 02 03 04 05 06
TEX = $(RNWINCLUDES:=.tex)
RFILES = $(RNWINCLUDES:=.R)
RNWFILES = $(INCLUDES:=.Rnw)

all: $(MAIN).pdf
$(MAIN).pdf: $(TEX) $(MAIN).tex

R: $(RFILES)

view: all
	SumatraPDF $(MAIN).pdf &

.Rnw.R:
	R CMD Stangle $<

.Rnw.tex:
	R CMD Sweave $<

.tex.pdf:
	pdflatex $<
	bibtex $*
	pdflatex $<
	pdflatex $<

clean:
	rm -fv $(MAIN).pdf $(MAIN).tex $(TEX) $(RFILES)
	rm -fv *.aux *.dvi *.log *.toc *.bak *~ *.blg *.bbl *.lot *.lof
	rm -fv *.nav *.snm *.out *.pyc \#*\# _region_* _tmp.* *.vrb
	rm -fv Rplots.pdf *.RData