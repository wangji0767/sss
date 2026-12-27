SHELL := /bin/bash
CXX := g++
CXXFLAGS := -std=c++17 -O3 -mavx2 -mbmi -mbmi2 -mpopcnt -mlzcnt -Wall -Wextra -Wpedantic -MMD -MP
LDFLAGS :=

BUILDDIR := build
BINDIR := $(BUILDDIR)/bin
OBJDIR := $(BUILDDIR)/obj

TARGET := mkcb
SRC := src/main.cpp
OBJ := $(OBJDIR)/main.o
BIN := $(BINDIR)/$(TARGET)

DEPS := $(OBJ:.o=.d)

.PHONY: all clean

all: $(BIN)

$(OBJDIR) $(BINDIR):
	@mkdir -p $@

$(BIN): $(OBJ) | $(BINDIR)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

$(OBJDIR)/%.o: src/%.cpp | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -I. -c $< -o $@

clean:
	$(RM) -r $(BUILDDIR)

-include $(DEPS)

.PHONY: legacy-bnb
legacy-bnb: $(BINDIR)/mkcb-legacy-bnb

$(BINDIR)/mkcb-legacy-bnb: $(SRC) $(wildcard src/*.hpp) | $(BINDIR)
	$(CXX) $(CXXFLAGS) -DLGR_LEGACY_BNB -I. $(SRC) -o $@ $(LDFLAGS)

.PHONY: no-power
no-power: $(BINDIR)/mkcb-no-power

$(BINDIR)/mkcb-no-power: $(SRC) $(wildcard src/*.hpp) | $(BINDIR)
	$(CXX) $(CXXFLAGS) -DLGR_NO_POWER -I. $(SRC) -o $@ $(LDFLAGS)

.PHONY: sparse-no-power
sparse-no-power: no-power $(BUILDDIR)/sparse/sparse

$(BUILDDIR)/sparse/sparse: research/sparse/sparse.cpp research/sparse/local.hpp
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

.PHONY: layer1-kdn check-layer1-kdn
layer1-kdn: $(BINDIR)/layer1-runner

$(BINDIR)/layer1-runner: research/layer1_reduction/runner.cpp $(wildcard src/*.hpp) | $(BINDIR)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

$(BINDIR)/check-layer1-kdn: tests/layer1_peel_kdn.cpp $(wildcard src/*.hpp) | $(BINDIR)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

check-layer1-kdn: $(BINDIR)/check-layer1-kdn
	$<

.PHONY: drop-quality check-drop-quality
drop-quality:
	bash research/drop_quality/build.sh

check-drop-quality:
	bash research/drop_quality/check.sh

.PHONY: clean-drop clean-drop-legacy
clean-drop: $(BINDIR)/layer1-runner

clean-drop-legacy:
	mkdir -p build/clean
	$(CXX) -std=c++17 -O3 -DNDEBUG -Wall -Wextra -Werror research/clean_drop/compare.cpp -o build/clean/compare
	$(CXX) -std=c++17 -O3 -DNDEBUG -Wall -Wextra -Werror research/clean_drop/guard.cpp -o build/clean/guard

.PHONY: check-clean-drop
check-clean-drop:
	mkdir -p build/clean
	$(CXX) -std=c++17 -O1 -g -Wall -Wextra -Werror -no-pie -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all tests/clean_drop.cpp -o build/clean/check
	build/clean/check
