LATEXMK = latexmk
TARGET = hgidh_dual_kernel_attack_ja
CACHE_DIR = $(CURDIR)/.texlive-cache
TEX_ENV = TEXMFVAR=$(CACHE_DIR)/texmf-var \
	TEXMFCONFIG=$(CACHE_DIR)/texmf-config \
	TEXMFHOME=$(CACHE_DIR)/texmf-home

.PHONY: all clean distclean

all: $(TARGET).pdf

$(TARGET).pdf: $(TARGET).tex $(wildcard sections/*.tex) references.bib
	mkdir -p $(CACHE_DIR)/texmf-var $(CACHE_DIR)/texmf-config $(CACHE_DIR)/texmf-home
	$(TEX_ENV) $(LATEXMK) -silent -lualatex -interaction=nonstopmode -halt-on-error $(TARGET).tex

clean:
	$(TEX_ENV) $(LATEXMK) -silent -c $(TARGET).tex

distclean:
	$(TEX_ENV) $(LATEXMK) -silent -C $(TARGET).tex
