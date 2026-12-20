#ifndef PF_UMI_RULE_H
#define PF_UMI_RULE_H

/* Stable identifiers for the grouping rule. Keep the mode for older readers.
 * Change the identifier when the corresponding grouping behavior changes. */
static inline const char *pf_umi_rule(int legacy) {
    return legacy ? "legacy_one_hop_max_lex_v2" : "connected_v1";
}

#endif
