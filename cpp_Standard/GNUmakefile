# GNU Make loads this checkout-only file before the production Makefile.
include Makefile

pofk-inference-test: src/process_main/POFKInference.o
	@set -eu; test_dir=$$(mktemp -d /tmp/fq-pofk-inference-XXXXXX); \
	    trap 'rm -rf "$$test_dir"' EXIT; \
	    $(CXX) $(CPPFLAGS) $(filter-out -MMD -MP,$(CXXFLAGS)) $(LDFLAGS) \
	        tests/POFKInferenceTest.cpp $^ $(LDLIBS) -o "$$test_dir/pofk-test"; \
	    "$$test_dir/pofk-test"

.PHONY: pofk-inference-test

# Exercise the public Stage 8 catalogue with controlled pixel-worker packets.
pofk-catalogue-test: Fourier_Quad_Pipe
	bash tests/POFKCatalogueTest.sh

.PHONY: pofk-catalogue-test

# Verify spatial PSF reconstruction on held-out positions and phases.
pofk-psf-test: src/process_main/EmpiricalPSF.o
	@set -eu; test_dir=$$(mktemp -d /tmp/fq-pofk-psf-XXXXXX); \
	    trap 'rm -rf "$$test_dir"' EXIT; \
	    $(CXX) $(CPPFLAGS) $(filter-out -MMD -MP,$(CXXFLAGS)) $(LDFLAGS) \
	        tests/EmpiricalPSFTest.cpp $^ $(LDLIBS) -o "$$test_dir/psf-test"; \
	    "$$test_dir/psf-test"

.PHONY: pofk-psf-test

# Exercise the Stage 3 fixed-centre photometry cut and independent plane error.
pofk-stamp-test: $(filter src/process_main/% src/general/%,$(OBJS)) \
                 src/CatalogLayout.o src/RuntimeConfig.o \
                 src/process_init/FilenameMatcher.o src/process_init/FitsExtractor.o
	@set -eu; test_dir=$$(mktemp -d /tmp/fq-pofk-stamp-XXXXXX); \
	    trap 'rm -rf "$$test_dir"' EXIT; \
	    $(AR) rcs "$$test_dir/stamps.a" $^; \
	    $(CXX) $(CPPFLAGS) $(filter-out -MMD -MP,$(CXXFLAGS)) $(LDFLAGS) \
	        tests/POFKStampsTest.cpp "$$test_dir/stamps.a" $(LDLIBS) -o "$$test_dir/stamp-test"; \
	    "$$test_dir/stamp-test"

.PHONY: pofk-stamp-test

# Exercise the Type 4 selector and the shared PSF selection routines.
stage5-selection-test: src/process_main/PSFMorphology.o src/process_main/PSFStarSelection.o src/process_main/LinearSolve.o
	@set -eu; test_dir=$$(mktemp -d /tmp/fq-stage5-selection-XXXXXX); \
	    trap 'rm -rf "$$test_dir"' EXIT; \
	    for test in PSFMorphologyTest PSFStarSelectionTest; do \
	        $(CXX) $(CPPFLAGS) $(filter-out -MMD -MP,$(CXXFLAGS)) $(LDFLAGS) \
	            "tests/$$test.cpp" $^ $(LDLIBS) -o "$$test_dir/$$test"; \
	        "$$test_dir/$$test"; \
	    done

.PHONY: stage5-selection-test

# Link the Stage 1 regressions against the same objects as the executable.
stage1-test: $(filter-out main.o,$(OBJS))
	@set -eu; test_dir=$$(mktemp -d /tmp/fq-stage1-tests-XXXXXX); \
	    trap 'rm -rf "$$test_dir"' EXIT; \
	    $(AR) rcs "$$test_dir/pipeline.a" $^; \
	    for test in FitsSipHeaderTest AstrometryDynamicCapacityTest EntropyDefectMaskTest Stage1ImageKernelsTest; do \
	        $(CXX) $(CPPFLAGS) $(filter-out -MMD -MP,$(CXXFLAGS)) $(LDFLAGS) \
	            "tests/$$test.cpp" "$$test_dir/pipeline.a" $(LDLIBS) -o "$$test_dir/$$test"; \
	        "$$test_dir/$$test"; \
	    done

.PHONY: stage1-test

# Exercise the science-mask, sky metadata and source/noise contracts together.
main-science-test: $(filter-out main.o,$(OBJS))
	@set -eu; test_dir=$$(mktemp -d /tmp/fq-main-science-XXXXXX); \
	    trap 'rm -rf "$$test_dir"' EXIT; \
	    $(AR) rcs "$$test_dir/pipeline.a" $^; \
	    $(CXX) $(CPPFLAGS) $(filter-out -MMD -MP,$(CXXFLAGS)) $(LDFLAGS) \
	        tests/MainProcessScienceTest.cpp "$$test_dir/pipeline.a" $(LDLIBS) -o "$$test_dir/science"; \
	    "$$test_dir/science" "$$test_dir"; \
	    $(CXX) $(CPPFLAGS) $(filter-out -MMD -MP,$(CXXFLAGS)) $(LDFLAGS) \
	        tests/RuntimeConfigTest.cpp "$$test_dir/pipeline.a" $(LDLIBS) -o "$$test_dir/config"; \
	    "$$test_dir/config" pipeline.example.ini

.PHONY: main-science-test
