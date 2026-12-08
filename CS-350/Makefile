CC = gcc
CFLAGS = -Wall -Wextra -O2 -fopenmp
LDFLAGS = -fopenmp
LDLIBS = -lm

TARGETS = n_body_improve parallel_n_body n_body_second

# Default target: build both executables
all: $(TARGETS)

# Pattern rule: compile and link each .c file into its own executable
%: %.c
	$(CC) $(CFLAGS) $(LDFLAGS) $< -o $@ $(LDLIBS)

.PHONY: all clean
clean:
	rm -f $(TARGETS) *.o *.exe
