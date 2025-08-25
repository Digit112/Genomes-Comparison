#ifndef LEVENSHTEIN
#define LEVENSHTEIN

#include <cmath>
#include <cstdio>
#include <cstdint>

#include <limits>
#include <stdexcept>
#include <string>

#include "fasta.cpp"

// Just used to format debug output.
std::string pad_start(std::string original, int target_length, char padding_char) {
	if (original.length() < target_length) {
        int num_padding = target_length - original.length();
        original.insert(original.begin(), num_padding, padding_char);
    }
	
	return original;
}

class LevenshteinMatrix {
public:
	// Genomes to compare.
	const fasta& a;
	const fasta& b;
	
	// Maximum difference, restricts the memory utilized by the program.
	// The algorithm will detect if the specified max_diff is insufficient to
	// determine the true differences between two strings.
	uint32_t max_diff;
	
	// Stores the result of comparison
	// If this is equal to max_diff, it should be assumed that the real differences is *at least* max_diff.
	// Otherwise, the value is the correct difference.
	uint32_t actual_diff;
	
	// Index of the last completed row.
	// We only store two (partial) rows at a time.
	uint32_t last_full_row;
	uint32_t* row_pair[2];
	uint32_t row_pair_length[2];
	
	bool debug;
	
	LevenshteinMatrix(const fasta& a, const fasta& b, uint32_t max_diff, bool debug=false) :
	a(a), b(b), max_diff(max_diff), actual_diff(0), debug(debug),
	last_full_row(0) {
		row_pair[0] = new uint32_t[max_diff];
		row_pair[1] = new uint32_t[max_diff];
	}
	
	~LevenshteinMatrix() {
		delete[] row_pair[0];
		delete[] row_pair[1];
	}
	
	// Gives the index into this.row_pair[r] which produces the value expected at row_pair[r, c]
	// Allows accessing the diagonals as if this were a full matrix.
	uint32_t offset_c_coord(uint32_t r, uint32_t c) {
		return c - std::max(r - max_diff, (uint32_t) 1);
	}
	
	// Gives the index into this.row_pair which produces the expected row
	uint32_t offset_r_coord(uint32_t r) {
		return r - last_full_row;
	}
	
	// Gets the minimum writable column index on this row.
	uint32_t get_min_c(uint32_t r) {
		return std::max(r - max_diff, (uint32_t) 1);
	}
	
	// Gets the maximum writable column index on this row.
	uint32_t get_max_c(uint32_t r) {
		return std::min(r + max_diff, b.total_length);
	}
	
	// Gets the maximum writable row index on this column.
	uint32_t get_max_r(uint32_t c) {
		return std::min(c + max_diff, a.total_length);
	}
	
	// Gets the Levenshtein distance between the prefixes of lengths r and c of the strings in question.
	uint32_t get(uint32_t r, uint32_t c) {
		if (r < 0 || r > a.total_length) throw std::runtime_error("Invalid coordinate.");
		if (c < 0 || c > b.total_length) throw std::runtime_error("Invalid coordinate.");
		
		if (r < last_full_row) throw std::runtime_error("Row already discarded.");
		if (r > last_full_row + 1) throw std::runtime_error("Row not yet generated.");
		
		// Left and Top walls of matrix.
		if (c == 0) return r;
		if (r == 0) return c;
		
		// Outside the matrix's diagonals.
		if (std::abs((int64_t) r - c) > max_diff) return std::numeric_limits<double>::infinity();
		
		c = offset_c_coord(r, c);
		r = offset_r_coord(r);
		
//		console.log("Accessing [" + r + ", " + c + "] -> [" + r + "][" + c + "] -> " + this.row_pair[r][c])
		
		if (c >= row_pair_length[r]) throw std::runtime_error("Cell not yet generated.");
		
		return row_pair[r][c];
	}
	
	void advance_rows() {
		uint32_t* temp = row_pair[0];
		row_pair[0] = row_pair[1];
		row_pair[1] = temp;
		
		row_pair_length[0] = row_pair_length[1];
		row_pair_length[1] = 0;
		
		last_full_row++;
		
		// Log the completed row.
		if (debug) {
			std::string debug_str = std::string();
			debug_str.append(pad_start(std::to_string(last_full_row), 3, ' '));
			for (uint32_t i = 1; i < get_min_c(last_full_row); i++) {
				debug_str.append("  .");
			}
			for (uint32_t i = 0; i < row_pair_length[0]; i++) {
				debug_str.append(pad_start(std::to_string(row_pair[0][i]), 3, ' '));
			}
			for (uint32_t i = get_max_c(last_full_row); i < b.total_length; i++) {
				debug_str.append("  .");
			}
			
			printf("%s\n", debug_str);
		}
	}
};

#endif