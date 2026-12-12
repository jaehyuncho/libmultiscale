manual:
	latex units.tex
	dvips -Ppdf -G0 units.dvi -o units.ps
#	latex2html -local_icons manual.tex 
	ps2pdf -dPDFsettings=/prepress units.ps units.pdf


clean:
	rm -f *.aux *.log *.pdf *.ps *.dvi *.bbl *.blg *.toc *.out* *~	
