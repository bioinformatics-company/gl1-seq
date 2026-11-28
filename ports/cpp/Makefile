# gl1-seq v3 C++17 port. Standard library only.
#   make          build libgsq.a, gsq_test and gsq_id
#   make test     run the conformance vectors (exit status 0 = every vector reproduced)
#   make CXX=clang++
CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra
VECTORS  ?= ../../tests/vectors

LIB_SRC := src/hash.cpp src/json.cpp src/core.cpp src/layers.cpp src/certify.cpp
LIB_OBJ := $(LIB_SRC:.cpp=.o)

all: gsq_test gsq_id

libgsq.a: $(LIB_OBJ)
	$(AR) rcs $@ $^

src/%.o: src/%.cpp gsq.hpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

src/certify.o: src/unicode_lower.inc

gsq_test: tools/gsq_test.cpp libgsq.a gsq.hpp
	$(CXX) $(CXXFLAGS) tools/gsq_test.cpp libgsq.a -o $@

gsq_id: tools/gsq_id.cpp libgsq.a gsq.hpp
	$(CXX) $(CXXFLAGS) tools/gsq_id.cpp libgsq.a -o $@

test: gsq_test
	./gsq_test $(VECTORS)

# Differential check against the Python reference (needs python3 with numpy; see README).
PYTHON ?= python3
SEED   ?= 1
SCALE  ?= 1
xcheck: gsq_test
	$(PYTHON) tools/xcheck_gen.py --repo ../.. --seed $(SEED) --scale $(SCALE) --out xcheck_cases.json
	./gsq_test --xcheck xcheck_cases.json

clean:
	rm -f $(LIB_OBJ) libgsq.a gsq_test gsq_id xcheck_cases.json

.PHONY: all test xcheck clean
