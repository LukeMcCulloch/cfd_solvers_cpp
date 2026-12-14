########################################################################################
# Build:   make            (Linux, macOS, WSL, MSYS2)
# Eigen:   found with pkg-config; override with   make EIGEN_INC=/path/to/eigen3
#          (install table in include/GetEigen.h)
########################################################################################

# pkg-config should find Eigen on Ubuntu, Homebrew (Apple Silicon or Intel) and MSYS2 without editing anything (todo: untested)
EIGEN_INC ?= $(patsubst -I%,%,$(shell pkg-config --cflags-only-I eigen3 2>/dev/null))
ifeq ($(strip $(EIGEN_INC)),)
  EIGEN_INC = /usr/include/eigen3
endif

TARGET   = run/Euler2D
CXXFLAGS = -std=c++17 -O3 -Wall -Wextra -pedantic -I./include -isystem $(EIGEN_INC)
# -isystem marks Eigen as a system header, so its warnings don't show up as part of cfd_solvers


########################################################################################

HEADERS := $(wildcard include/*.h) $(wildcard include/*.hpp)
SOURCES := $(wildcard src/*.cpp)
OBJECTS := $(addprefix obj/,$(notdir $(SOURCES:.cpp=.o)))

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(CXX) $(CXXFLAGS) $(OBJECTS) -o $@

obj/%.o: src/%.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@

clean:
	rm -f $(OBJECTS) $(TARGET) $(TARGET).exe

.PHONY: all clean


# Using the conventional names (CXX, CXXFLAGS) means users, CI and IDEs can switch compilers without editing the file
# check with: make -p | grep '^CXX'