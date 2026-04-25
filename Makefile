CXX = g++
CXXFLAGS = -O3 -march=native -fopenmp -std=c++17
TARGET = goldbach_verifier
SRC = goldbach_verifier.cpp

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(SRC)

clean:
	rm -f $(TARGET)

test: $(TARGET)
	./$(TARGET) 6 100000000 24 4 1000000 1000

.PHONY: clean test
