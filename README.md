# Genomes Comparison

A funky little program designed to measure the Levenshtein difference between two genomes.

it is fairly common knowledge that genetic mutations affecting individual base pairs take the form of insertions, deletions, and substitions. Of course, many others are possible, and especially a lot of things can happen on larger scales.
For this reason, measuring the similarity of two genomes is unfortunately a very complicated and nuanced undertaking.

Mutations on strings have a similar property, becasue a genome *is* a string from a computational perspective, and computer science also has many tools for measuring the difference between strings generically.
Perhaps the simplest among them which accounts for insertions and deletions is the Levenshtein distance.
This algorithm computes the minimally-weighted sequence of insertion, deletion, and substution operations that transmute one string into the other.

The Levenshtein distance is bounded above by the maximum length of the two strings being compared. Dividing the actual distance by this bound can therefore serve as a rough estimate of the percent difference between two strings.
So, this project aims to produce a first approximation similarity metric between two genomes.
