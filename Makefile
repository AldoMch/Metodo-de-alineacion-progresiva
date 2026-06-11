CXX = g++
CXXFLAGS = -std=c++17 -Wall -Wextra -O3
TARGET = guide_tree

all: $(TARGET)

$(TARGET): main.cpp needleman_wunsch.hpp upgma.hpp
	$(CXX) $(CXXFLAGS) -o $(TARGET) main.cpp

clean:
	rm -f $(TARGET)
