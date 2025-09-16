SRCS = $(shell find . -maxdepth 1 -name "*.c*") 

OBJS = $(addsuffix .o, $(basename $(SRCS)))

EXEC = ParaHCEC

# LIBS = -g -lkissat -LhKis/build 
LIBS = -lprs -Lprs \
	   -lpthread -pthread -lz -lm -lboost_thread -lboost_date_time -lboost_system -fopenmp -ldl -lgomp -lc -fopenmp\
	   -lkissat -Lprs/solvers/kissat-inc/build

CXXFLAGS=-Ofast -Iprs -mavx2 -std=c++17 -march=native

$(EXEC): $(OBJS)
	$(CXX) -o $@ $^ $(CXXFLAGS) $(LIBS)

%.o: %.cpp
	$(CXX) -c $< -o $@ $(CXXFLAGS) $(LIBS)

clean:
	rm -f $(OBJS) $(EXEC)
 