CXX      ?= g++
CXXFLAGS ?= -O3 -DNDEBUG
CXXFLAGS += -std=c++17 -Wall -Wextra -Wconversion -Wno-sign-conversion
TARGET    = preprocess

.PHONY: all clean

all: $(TARGET)

$(TARGET): preprocess.cc class.h common.h load_data.h community_order.h acc_order.h reorder.h
	$(CXX) $(CXXFLAGS) -o $@ preprocess.cc

clean:
	$(RM) $(TARGET)
