include Makefile

PYTHON ?= python3
MPIEXEC ?= mpiexec
MPIEXEC_FLAGS ?=

CATALOG_TEST = $(BUILD_DIR)/test_catalogs
CATALOG_OBJECTS = $(filter $(BUILD_DIR)/bcg_dr9% $(BUILD_DIR)/bcg_column_mapping.o $(BUILD_DIR)/bcg_cut_expression.o $(BUILD_DIR)/esd_config.o $(BUILD_DIR)/esd_lenses.o,$(OBJECTS))
SELECTION_TEST = $(BUILD_DIR)/test_search_and_cuts
SELECTION_OBJECTS = $(addprefix $(BUILD_DIR)/,esd_config.o bcg_column_mapping.o bcg_shear_catalog.o bcg_shear_cuts.o bcg_cut_expression.o)

$(CATALOG_TEST): tests/catalogs.cpp $(CATALOG_OBJECTS) Makefile GNUmakefile
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(LDFLAGS) -Iinclude -o $@ $< $(CATALOG_OBJECTS) $(LDLIBS)

test-catalogs: $(CATALOG_TEST)
	$(PYTHON) tests/catalogs.py $(CATALOG_TEST) $(MPIEXEC) $(MPIEXEC_FLAGS)

$(SELECTION_TEST): tests/search_and_cuts.cpp include/bcg_pdf_sym.hpp $(SELECTION_OBJECTS) Makefile GNUmakefile
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(LDFLAGS) -Iinclude -o $@ $< $(SELECTION_OBJECTS) $(LDLIBS)

test-search-and-cuts: $(SELECTION_TEST)
	$(PYTHON) tests/search_and_cuts.py $(SELECTION_TEST) $(MPIEXEC) $(MPIEXEC_FLAGS)

test-stages: $(TARGET)
	$(PYTHON) tests/stages.py $(TARGET) $(MPIEXEC) $(MPIEXEC_FLAGS)

test-photoz: $(TARGET)
	$(PYTHON) tests/photoz.py $(TARGET) $(MPIEXEC) $(MPIEXEC_FLAGS)

test-systematics: $(TARGET)
	$(PYTHON) tests/systematics.py $(TARGET) $(MPIEXEC) $(MPIEXEC_FLAGS)

clean: clean-tests

clean-tests:
	rm -f $(CATALOG_TEST) $(SELECTION_TEST)

.PHONY: test-photoz test-catalogs test-search-and-cuts test-stages test-systematics clean-tests
