// Run in a temporary directory using scripts/test_cr_multi.sh.
#include "PfMultiConfig.h"
#include <cassert>

static PfMultiConfig::Config parse(const std::string& text) {
    std::ofstream("config.csv") << text;
    return PfMultiConfig::parseConfig("config.csv");
}

static void rejects(const std::string& text, const std::string& expected) {
    try {
        parse(text);
    } catch (const std::runtime_error& ex) {
        assert(std::string(ex.what()).find(expected) != std::string::npos);
        return;
    }
    assert(false && "invalid config accepted");
}

int main() {
    const std::string header =
        "[libraries]\nfastqs,sample,library_type,feature_types,star_library_id,star_chemistry,star_feature_ref\n";
    const std::string libs = header +
        "gex,S1,Gene Expression,Gene Expression,gex\n"
        "\"reads,one\",S1,CRISPR Guide Capture,CRISPR Guide Capture,guides,NXT,ref.csv\n";
    const std::string feature = "[feature]\nref,ref.csv\n";
    const std::string reference = "[reference]\npath,genome\n";
    const std::string samples = "[samples]\nsample_id,ocm_barcode_ids,description\nS1,OB1|OB2,\"two, tags\"\n";
    std::ofstream("ref.csv") << "id,name,sequence,feature_type\n";
    // Exercise each section both at end of file and followed by another.
    for (const auto& text : {libs + feature + reference + samples, samples + libs + feature + reference,
                             reference + samples + libs + feature, feature + reference + samples + libs}) {
        const auto config = parse(text);
        assert(config.libraries.size() == 2);
        assert(config.featureRef == "ref.csv" && config.referencePath == "genome");
        const auto gex = config.getGexLibraries();
        const auto guides = config.getFeatureLibraries("crispr-guide_capture");
        assert(gex.size() == 1 && gex[0].starLibraryId == "gex" && gex[0].gem_well == "1");
        assert(guides.size() == 1 && guides[0].fastqs == "reads,one");
        assert(guides[0].starChemistry == "nxt" && guides[0].starFeatureRef == "./ref.csv");
        assert(config.samples.size() == 1 && config.samples[0].description == "two, tags");
        assert(config.samples[0].resolvedOcmIds() == std::vector<std::string>({"OB1", "OB2"}));
    }
    for (const std::string nl : {"\n", "\r\n"}) {
        const auto cfg = parse("[libraries]" + nl +
            "fastqs,sample,feature_types,star_feature_caller,star_feature_call_min_umi" + nl +
            "guides,S1,CRISPR Guide Capture,dominant,17" + nl);
        assert(cfg.libraries.at(0).starFeatureCallMinUmi == 17);
        const auto ids = parse("[libraries]" + nl + "fastqs,sample,feature_types,star_library_id" + nl +
                               "guides,S1,CRISPR Guide Capture,guides" + nl + samples);
        assert(ids.libraries.at(0).starLibraryId == "guides");
    }
    for (const auto& suffix : {std::string(), feature}) {
        rejects(header + "x,S1,GEX,GEX,one,bad,\n" + suffix, "Invalid star_chemistry");
        rejects(libs + "x,S1,GEX,GEX,gex,,\n" + suffix, "Duplicate star_library_id");
    }
    // A trailing headerless section is ignored. At a boundary it is invalid.
    assert(parse("[libraries]\n").libraries.empty());
    rejects("[libraries]\n\n" + feature, "libraries section has no header");
    std::cout << "PASS: PfMulti config section order, overrides and rejection cases\n";
}
