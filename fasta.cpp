#ifndef FASTA
#define FASTA

#include <cstdint>
#include <vector>

struct {
	char desc[128];
	
	// Index of the first base pair letter in this sequence (excludes the description)
	uint32_t index;
	uint32_t length;
	
	// Fraction of the genome which was read that consists of unknown characters.
	double incompleteness;
} sequence;

class fasta {
public:
	std::vector<struct sequence> sequences;
	
	// File from which this sequence is read.
	FILE* fin;
	
	uint32_t total_length;
	double overall_incompleteness;
};

#endif