#include "feature_packed.h"

unsigned char seq2code[256];
char code2seq[256][4];
unsigned char diff2Hamming[256];

void initseq2Code(void) {
    memset(seq2code, 0, sizeof(seq2code));
    seq2code['C'] = 1;
    seq2code['G'] = 2;
    seq2code['T'] = 3;
}

void initcode2seq(void) {
    for (int byte = 0; byte < 256; ++byte)
        for (int base = 0; base < 4; ++base)
            code2seq[byte][base] = "ACGT"[(byte >> feature_base_shift(base)) & 3];
}

void initdiff2hamming(unsigned char *difference) {
    for (int byte = 0; byte < 256; ++byte) {
        difference[byte] = 0;
        for (int base = 0; base < 4; ++base)
            if ((byte >> feature_base_shift(base)) & 3) ++difference[byte];
    }
}

int string2code(char *string, int sequence_length, unsigned char *code) {
    const unsigned char *seq = (const unsigned char *)string;
    int bytes = 0;
    while (sequence_length >= 4) {
        code[bytes++] = (seq2code[seq[0]] << feature_base_shift(0)) |
                        (seq2code[seq[1]] << feature_base_shift(1)) |
                        (seq2code[seq[2]] << feature_base_shift(2)) |
                         seq2code[seq[3]];
        seq += 4;
        sequence_length -= 4;
    }
    if (sequence_length > 0) {
        unsigned char last = 0;
        for (int i = 0; i < sequence_length; ++i)
            last |= seq2code[seq[i]] << feature_base_shift(i);
        code[bytes++] = last;
    }
    return bytes;
}

void feature_decode_bases(const unsigned char *code, char *string, int bases) {
    while (bases >= 4) {
        memcpy(string, code2seq[*code++], 4);
        string += 4;
        bases -= 4;
    }
    if (bases > 0) memcpy(string, code2seq[*code], bases);
    string[bases] = '\0';
}

void code2string(unsigned char *code, char *string, int bytes) {
    feature_decode_bases(code, string, 4 * bytes);
}
