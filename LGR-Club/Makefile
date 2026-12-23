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
