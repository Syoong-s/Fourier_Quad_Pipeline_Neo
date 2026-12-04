# GNU Make loads this checkout-only file before the production Makefile.
include Makefile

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
