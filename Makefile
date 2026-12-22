CXX = g++
CXXFLAGS = -std=c++17 -O3 -Wall -Wextra

SRCS = lab1/main.cpp lab1/src/heap_sort.cpp lab1/src/kahn.cpp lab1/bench/benchmark.cpp
OBJS = $(SRCS:.cpp=.o)
TARGET = lab1/lab1_exec

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) -o $@ $(OBJS)

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

clean:
	rm -f $(OBJS) $(TARGET) lab1/bench/*.csv

.PHONY: all clean

