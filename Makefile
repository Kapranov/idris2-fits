IDRIS2        ?= idris2
PYTHON        ?= python3
PKG_NAME      := idris2-fits.ipkg
PKG_ID        := idris2-fits
SYS_IDRIS_DIR := $(shell unset IDRIS2_PREFIX IDRIS2_PACKAGE_PATH; $(IDRIS2) --libdir)

# Automatically detect system Idris 2 lib directory and configure user-local prefix
IDRIS2_SYS_LIB := $(shell $(IDRIS2) --libdir 2>/dev/null || echo /usr/lib/idris2-0.8.0)
IDRIS2_PREFIX  ?= $(HOME)/.idris2
IDRIS2_VER_DIR := $(notdir $(IDRIS2_SYS_LIB))

# export IDRIS2_PREFIX
# export IDRIS2_PACKAGE_PATH := $(IDRIS2_PREFIX)/$(IDRIS2_VER_DIR):$(IDRIS2_SYS_LIB)
# export IDRIS2_DATA         := $(IDRIS2_SYS_LIB)/support

override export IDRIS2_PREFIX := $(HOME)/.idris2
override export IDRIS2_PACKAGE_PATH := $(IDRIS2_PREFIX)/idris2-0.8.0:$(SYS_IDRIS_DIR)
override export IDRIS2_DATA := $(SYS_IDRIS_DIR)/support
override export IDRIS2_LIBS := $(SYS_IDRIS_DIR)/lib

.PHONY: all build install test demo verify clean check

all: build install test

## Type-check and compile all modules in idris2-fits.ipkg
build:
	$(IDRIS2) --build $(PKG_NAME)

## Install package into user-local IDRIS2_PREFIX (no sudo required)
install: build
	mkdir -p "$(IDRIS2_PREFIX)"
	$(IDRIS2) --install $(PKG_NAME)

## Run the automated verification suite (7 test groups)
test: install
	$(IDRIS2) -p $(PKG_ID) --exec main tests/TestSuite.idr

## Run the end-to-end source detection + photometry catalog demo
demo: install
	$(IDRIS2) -p $(PKG_ID) --exec main examples/PipelineDemo.idr

## Cross-verify generated survey_catalog.fits using Astropy (checksums + 17 columns)
verify: demo
	$(PYTHON) -c "\
from astropy.io import fits; \
from astropy.table import Table; \
hdul = fits.open('survey_catalog.fits', checksum=True); \
hdul.info(); \
t = Table.read('survey_catalog.fits', hdu='PHOT_CATALOG'); \
t.pprint_all(); \
hdul.close()"

## Run full test suite + Astropy verification
check: test verify

## Remove build artifacts and generated FITS outputs
clean:
	$(IDRIS2) --clean $(PKG_NAME)
	rm -rf build *.fits
