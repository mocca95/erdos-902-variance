.PHONY: all check audit examples paper
all: check audit examples paper

check:
	@mkdir -p tmp
	python3 certify.py > tmp/checks.txt
	diff -u checks.txt tmp/checks.txt

audit:
	@mkdir -p tmp
	python3 crosscheck.py > tmp/audit.txt
	diff -u audit.txt tmp/audit.txt

examples:
	@mkdir -p tmp
	python3 paley.py > tmp/paley.txt
	diff -u paley.txt tmp/paley.txt

paper:
	@mkdir -p tmp/pdfs output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs paper.tex > tmp/pass1.txt
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs paper.tex > tmp/pass2.txt
	cp tmp/pdfs/paper.pdf output/pdf/paper.pdf
