.DEFAULT_GOAL := all
MPICC ?= mpicc
MPIEXEC ?= mpirun
RANKS ?= 2
PKG_CONFIG ?= pkg-config
CFLAGS ?= -O3 -std=c99 -Wall -Wstrict-prototypes
BUILD := build

ifeq ($(shell uname -s),Darwin)
OPENBLAS_ROOT ?= $(firstword $(wildcard /opt/homebrew/opt/openblas /usr/local/opt/openblas))
ifneq ($(OPENBLAS_ROOT),)
LAPACKE_LIBS ?=
endif
endif
BLAS_CFLAGS ?= $(shell $(PKG_CONFIG) --cflags openblas 2>/dev/null || $(PKG_CONFIG) --cflags cblas 2>/dev/null)
BLAS_LIBS ?= $(shell $(PKG_CONFIG) --libs openblas 2>/dev/null || $(PKG_CONFIG) --libs cblas 2>/dev/null || printf '%s' -lopenblas)
LAPACKE_CFLAGS ?= $(shell $(PKG_CONFIG) --cflags lapacke 2>/dev/null)
LAPACKE_LIBS ?= $(shell $(PKG_CONFIG) --libs lapacke 2>/dev/null || printf '%s' -llapacke)
INCLUDES := -Iinclude $(BLAS_CFLAGS) $(LAPACKE_CFLAGS)
ifneq ($(OPENBLAS_ROOT),)
INCLUDES += -I$(OPENBLAS_ROOT)/include
BLAS_SEARCH := -L$(OPENBLAS_ROOT)/lib -Wl,-rpath,$(OPENBLAS_ROOT)/lib
endif
LIBS := $(LAPACKE_LIBS) $(BLAS_LIBS) -lm

SOURCES := $(sort $(wildcard src/alloc/*.c src/corr/*.c src/utils/*.c))
COMMON := $(patsubst %.c,$(BUILD)/%.o,$(SOURCES))
DRIVERS := wilson tuning
TESTS := test_correlator_invariants test_current_contractions

.PHONY: all check check-reader check-example clean
all: $(addprefix $(BUILD)/,$(DRIVERS))

$(addprefix $(BUILD)/,$(DRIVERS)): $(BUILD)/%: $(BUILD)/src/%.o $(COMMON)
	$(MPICC) $(CFLAGS) $^ $(LDFLAGS) $(BLAS_SEARCH) $(LIBS) $(LDLIBS) -o $@

$(BUILD)/wilson: $(BUILD)/src/input.o

$(addprefix $(BUILD)/,$(TESTS)): $(BUILD)/%: $(BUILD)/tests/%.o $(COMMON)
	$(MPICC) $(CFLAGS) $^ $(LDFLAGS) $(BLAS_SEARCH) $(LIBS) $(LDLIBS) -o $@

$(BUILD)/%.o: %.c Makefile
	@mkdir -p $(@D)
	$(MPICC) $(CPPFLAGS) $(INCLUDES) $(CFLAGS) -MMD -MP -c $< -o $@

check-reader:
	python3 -B -m unittest discover -s tests -p test_reader.py

check: all check-reader $(addprefix $(BUILD)/,$(TESTS))
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $(BUILD)/test_current_contractions
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $(BUILD)/test_correlator_invariants

check-example: $(BUILD)/wilson
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $(MPIEXEC) -np $(RANKS) $< examples/all.in $(BUILD)/example.out
	python3 tests/check_example.py tests/all.reference $(BUILD)/example.out

clean:
	$(RM) -r $(BUILD)

-include $(COMMON:.o=.d) $(BUILD)/src/input.d $(addprefix $(BUILD)/src/,$(addsuffix .d,$(DRIVERS))) $(addprefix $(BUILD)/tests/,$(addsuffix .d,$(TESTS)))
