SRCS = $(shell find . -name "*.cpp") 
OBJS = $(addsuffix .o, $(basename $(SRCS)))
EXEC = PRS
STATIC_LIB = libprs.a
LIBS = -lkissat -Lsolvers/kissat-inc/build \
       -lpthread -pthread -lz -lm -lboost_thread -lboost_date_time -lboost_system -static

CXXFLAGS = -Isolvers/kissat-inc \
		   -std=c++11 -O3 -g

# $(EXEC): $(OBJS)
# 	$(CXX) -o $@ $^ $(CXXFLAGS) $(LIBS)

$(STATIC_LIB): $(OBJS)
	ar rcs $@ $^

%.o: %.cpp
	$(CXX) -c $< -o $@ $(CXXFLAGS) $(LIBS)

clean:
	rm -f $(OBJS) $(EXEC) $(STATIC_LIB)