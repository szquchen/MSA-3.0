CXX ?= g++
CXXFLAGS ?= -O2 -Wall -std=c++11
CPPFLAGS += -Iheader
OBJECTS = msa.o monomial.o polynomial.o

.PHONY: all clean depend
all: msa

msa: $(OBJECTS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

-include $(OBJECTS:.o=.d)
depend: $(OBJECTS)

clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.d) msa
