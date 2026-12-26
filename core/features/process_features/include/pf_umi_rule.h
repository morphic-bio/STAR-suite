#ifndef PF_UMI_RULE_H
#define PF_UMI_RULE_H

#include <stdint.h>
#include <string.h>

typedef enum {
    PF_UMI_CONNECTED = 0,
    PF_UMI_LEGACY,
    PF_UMI_WEIGHTED,
    PF_UMI_UNIQUE,
    PF_UMI_QUALITY,
    PF_UMI_QUALITY_DROP,
    PF_UMI_CORROBORATED
} pf_umi_mode;

typedef struct {
    pf_umi_mode mode;
    uint64_t seed;
} pf_umi_policy;

static inline int pf_umi_uses_quality(pf_umi_mode mode) {
    return mode == PF_UMI_QUALITY || mode == PF_UMI_QUALITY_DROP;
}

static inline int pf_umi_uses_seed(pf_umi_mode mode) {
    return mode == PF_UMI_WEIGHTED || mode == PF_UMI_QUALITY;
}

/* These policies vote on each corrected barcode / raw UMI before any neighbour merging. */
static inline int pf_umi_uses_raw(pf_umi_mode mode) {
    return mode == PF_UMI_WEIGHTED || mode == PF_UMI_UNIQUE ||
           mode == PF_UMI_CORROBORATED || pf_umi_uses_quality(mode);
}

static inline const char *pf_umi_name(pf_umi_mode mode) {
    switch (mode) {
        case PF_UMI_CONNECTED: return "connected";
        case PF_UMI_LEGACY: return "legacy";
        case PF_UMI_WEIGHTED: return "weighted";
        case PF_UMI_UNIQUE: return "unique";
        case PF_UMI_CORROBORATED: return "corroborated";
        case PF_UMI_QUALITY: return "quality";
        case PF_UMI_QUALITY_DROP: return "quality-drop";
    }
    return "invalid";
}

/* Stable identifiers. Change the identifier when the corresponding rule changes. */
static inline const char *pf_umi_rule(pf_umi_mode mode) {
    switch (mode) {
        case PF_UMI_CONNECTED: return "connected_v1";
        case PF_UMI_LEGACY: return "legacy_one_hop_max_lex_v2";
        case PF_UMI_WEIGHTED: return "identical_read_weighted_v1";
        case PF_UMI_UNIQUE: return "identical_unique_max_v1";
        case PF_UMI_CORROBORATED: return "identical_max_outright_v1";
        case PF_UMI_QUALITY: return "identical_max_phred_draw_v1";
        case PF_UMI_QUALITY_DROP: return "identical_max_phred_drop_v1";
    }
    return "invalid";
}

static inline int pf_parse_umi_mode(const char *text, pf_umi_mode *mode) {
    if (!strcmp(text, "connected")) *mode = PF_UMI_CONNECTED;
    else if (!strcmp(text, "legacy")) *mode = PF_UMI_LEGACY;
    else if (!strcmp(text, "weighted")) *mode = PF_UMI_WEIGHTED;
    else if (!strcmp(text, "unique")) *mode = PF_UMI_UNIQUE;
    else if (!strcmp(text, "corroborated")) *mode = PF_UMI_CORROBORATED;
    else if (!strcmp(text, "quality")) *mode = PF_UMI_QUALITY;
    else if (!strcmp(text, "quality-drop")) *mode = PF_UMI_QUALITY_DROP;
    else return -1;
    return 0;
}

/* Decimal only. Unsigned scanf/strtoull would also accept a minus sign. */
static inline int pf_parse_umi_seed(const char *text, uint64_t *seed) {
    uint64_t value = 0;
    if (!*text) return -1;
    for (; *text; ++text) {
        if (*text < '0' || *text > '9') return -1;
        unsigned digit = *text - '0';
        if (value > (UINT64_MAX - digit) / 10) return -1;
        value = value * 10 + digit;
    }
    *seed = value;
    return 0;
}

#endif
