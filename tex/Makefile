all:notes.pdf

toy-example.tex:toy-example.py
	python3 $< > $@

toy-strand.tex:toy-strand.py
	python3 $< > $@

toy-example.pdf:toy-example.tex
	pdflatex $<

toy-strand.pdf:toy-strand.tex
	pdflatex $<

notes.pdf:notes.tex minipan.bib toy-example.pdf toy-strand.pdf
	pdflatex $< && bibtex $(basename $<) && pdflatex $< && pdflatex $<

clean:
	rm -f notes.pdf toy-example.pdf toy-strand.pdf toy-example.tex toy-strand.tex *.aux *.log
