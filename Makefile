# Для omp
# # Makefile для Clang x86_64
# CXX := arch -x86_64 clang++
# CXXFLAGS := -std=c++17 -Wall -Wextra -O3 -Iinclude -Xpreprocessor -fopenmp
# LDFLAGS := -Llib -L/usr/local/opt/libomp/lib
# LDLIBS := -ltecio -lomp

# # Автоматическое определение пути к tecio
# TECIO_INCLUDE := $(wildcard lib/tecio/include)
# ifneq ($(TECIO_INCLUDE),)
#     CXXFLAGS += -I$(TECIO_INCLUDE)
# else
#     TECIO_INCLUDE_ALT := $(wildcard lib/tecio)
#     ifneq ($(TECIO_INCLUDE_ALT),)
#         CXXFLAGS += -I$(TECIO_INCLUDE_ALT)
#     endif
# endif

# CXXFLAGS += -I/usr/local/opt/libomp/include

# SRCDIR := src
# BINDIR := bin
# TARGET := $(BINDIR)/task

# SRCS := $(wildcard $(SRCDIR)/*.cpp)
# OBJS := $(SRCS:.cpp=.o)

# .PHONY: all clean

# all: $(TARGET)

# $(TARGET): $(OBJS) | $(BINDIR)
# 	$(CXX) $(OBJS) $(LDFLAGS) $(LDLIBS) -o $@

# $(BINDIR):
# 	mkdir -p $(BINDIR)

# $(SRCDIR)/%.o: $(SRCDIR)/%.cpp
# 	$(CXX) $(CXXFLAGS) -c $< -o $@

# clean:
# 	rm -f $(SRCDIR)/*.o
# 	rm -f $(TARGET)

# без omp
CXX := g++
CXXFLAGS := -std=c++17 -Wall -Wextra -O3 -Iinclude -Ilib/tecio
LDFLAGS := -Llib
LDLIBS := -ltecio

SRCDIR := src
BINDIR := bin
TARGET := $(BINDIR)/task

SRCS := $(wildcard $(SRCDIR)/*.cpp)
OBJS := $(SRCS:.cpp=.o)

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(OBJS) | $(BINDIR)
	$(CXX) $(OBJS) $(LDFLAGS) $(LDLIBS) -o $@

$(BINDIR):
	mkdir -p $(BINDIR)

$(SRCDIR)/%.o: $(SRCDIR)/%.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

clean:
	rm -f $(SRCDIR)/*.o
	rm -f $(TARGET)