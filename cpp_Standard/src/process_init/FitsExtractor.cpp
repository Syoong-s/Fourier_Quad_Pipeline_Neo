#include "process_init/FitsExtractor.hpp"
#include "InitConfig.hpp"

#include <fitsio.h>
#include <algorithm>
#include <array>
#include <cerrno>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fqinit {
namespace {
namespace fs = std::filesystem;
constexpr std::size_t kCopyBufferBytes = 16U * 1024U * 1024U;
constexpr std::uint64_t kFitsBlock = 2880;
constexpr unsigned kMaxHeaderBlocks = 8192;

enum class ImageState { Pending, Staged, Available, Failed };

struct PlannedImage {
    int hdu = 0;
    int ccdnum = 0;
    fs::path final_path;
    fs::path staged_path;
    bool isolated = false;
    bool sanitize = false;
    std::uint64_t offset = 0;
    std::uint64_t header_length = 0;
    std::uint64_t total_length = 0;
    std::string extname;
    ImageState state = ImageState::Pending;
};

struct ImageTask {
    std::size_t request_index;
    std::size_t image_index;
};
struct RawHdu {
    int hdu = 0;
    std::uint64_t offset = 0, header_length = 0, total_length = 0;
    bool image = false, compressed = false, unsafe = false, sanitize = false;
    int naxis = 0;
    int ccdnum = 0;
    bool has_ccdnum = false;
    bool ccdnum_present = false;
    std::string extname;
    std::string detector_id;
    int extver = 0;
};

std::string fitsDiagnostic(int status) {
    char msg[FLEN_STATUS] = {};
    fits_get_errstatus(status, msg);
    std::ostringstream out;
    out << msg;
    char detail[FLEN_ERRMSG] = {};
    while (fits_read_errmsg(detail)) out << "; " << detail;
    return out.str();
}
void closeFits(fitsfile*& f) {
    if (!f) return;
    int status = 0;
    fits_close_file(f, &status);
    f = nullptr;
}
void replaceAll(std::string& s, const std::string& from, const std::string& to) {
    if (from.empty()) return;
    std::size_t p = 0;
    while ((p = s.find(from, p)) != std::string::npos) {
        s.replace(p, from.size(), to);
        p += to.size();
    }
}
std::string trim(const std::string& s) {
    auto b = s.find_first_not_of(' ');
    if (b == std::string::npos) return {};
    return s.substr(b, s.find_last_not_of(' ') - b + 1);
}
std::pair<int, std::size_t> imageDatatype(int bitpix) {
    switch (bitpix) {
        case BYTE_IMG: return {TBYTE, 1};
        case SBYTE_IMG: return {TSBYTE, 1};
        case SHORT_IMG: return {TSHORT, 2};
        case USHORT_IMG: return {TUSHORT, 2};
        case LONG_IMG: return {TINT, 4};
        case ULONG_IMG: return {TUINT, 4};
        case LONGLONG_IMG: return {TLONGLONG, 8};
        case ULONGLONG_IMG: return {TULONGLONG, 8};
        case FLOAT_IMG: return {TFLOAT, 4};
        case DOUBLE_IMG: return {TDOUBLE, 8};
        default: throw std::runtime_error("unsupported BITPIX " + std::to_string(bitpix));
    }
}

// Reject only provably malformed OPTIONAL card syntax. For custom keywords,
// preserve any valid FITS representation; do not try to interpret their meaning.
bool isKeyword(const std::string& key) {
    if (key.empty() || key.size() > 8) return false;
    for (unsigned char c : key) {
        if (!((c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') ||
              c == '_' || c == '-')) return false;
    }
    return true;
}
bool validNumber(std::string s) {
    s = trim(s);
    if (s.empty()) return false;
    std::size_t i = 0, nd = 0;
    if (s[i] == '+' || s[i] == '-') ++i;
    while (i < s.size() && s[i] >= '0' && s[i] <= '9') { ++i; ++nd; }
    if (i < s.size() && s[i] == '.') {
        ++i;
        while (i < s.size() && s[i] >= '0' && s[i] <= '9') { ++i; ++nd; }
    }
    if (!nd) return false;
    if (i < s.size() && (s[i] == 'E' || s[i] == 'D' || s[i] == 'e' || s[i] == 'd')) {
        ++i;
        if (i < s.size() && (s[i] == '+' || s[i] == '-')) ++i;
        std::size_t start = i;
        while (i < s.size() && s[i] >= '0' && s[i] <= '9') ++i;
        if (start == i) return false;
    }
    return i == s.size();
}
bool validInteger(std::string s) {
    s = trim(s);
    if (s.empty()) return false;
    std::size_t i = 0;
    if (s[i] == '+' || s[i] == '-') ++i;
    if (i == s.size()) return false;
    for (; i < s.size(); ++i) if (s[i] < '0' || s[i] > '9') return false;
    return true;
}
bool critical(const std::string& k) {
    static const std::set<std::string> names = {
        "SIMPLE", "XTENSION", "BITPIX", "NAXIS", "PCOUNT", "GCOUNT",
        "TFIELDS", "THEAP", "ZIMAGE", "ZCMPTYPE", "ZBITPIX", "ZNAXIS",
        "ZQUANTIZ", "ZDITHER0", "CCDNUM", "BLANK", "BSCALE", "BZERO",
        "CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2", "CD1_1", "CD1_2", "CD2_1", "CD2_2"
    };
    if (names.count(k)) return true;
    for (const char* p : {"NAXIS", "ZNAXIS", "ZTILE", "ZNAME", "ZVAL", "TTYPE",
                          "TFORM", "TSCAL", "TZERO", "TNULL"})
        if (k.rfind(p, 0) == 0) return true;
    return false;
}
bool invalidOptionalCard(const std::string& card) {
    if (card.size() != 80) return true;
    for (unsigned char c : card) if (c < 32 || c > 126) return true;
    const std::string key = trim(card.substr(0, 8));
    if (key.empty() || key == "COMMENT" || key == "HISTORY" ||
        key == "CONTINUE" || key == "HIERARCH" || key == "END") return false;
    if (!isKeyword(key) || card[8] != '=' || card[9] != ' ') return true;
    const std::string value = trim(card.substr(10));
    if (value.empty()) return false;  // FITS permits an undefined value.
    if (value.front() == '\'') {
        for (std::size_t i = card.find('\'', 10) + 1; i < card.size(); ++i) {
            if (card[i] != '\'') continue;
            if (i + 1 < card.size() && card[i+1] == '\'') { ++i; continue; }
            return false;
        }
        return true;
    }
    const std::string token = trim(value.substr(0, value.find('/')));
    if (token == "T" || token == "F") return false;
    if (token.size() >= 5 && token.front() == '(' && token.back() == ')') {
        auto comma = token.find(',');
        return comma == std::string::npos ||
               !validNumber(token.substr(1, comma-1)) ||
               !validNumber(token.substr(comma+1, token.size()-comma-2));
    }
    return !validNumber(token);
}

// Native FITS type, not CFITSIO's permissive type conversions: '7' is not an
// integer-valued FITS card, despite fits_read_key(...TINT) accepting it.
bool nativeKey(fitsfile* f, const char* key, bool integer, bool optional = false) {
    int s = 0;
    char card[FLEN_CARD] = {};
    fits_read_card(f, key, card, &s);
    if (s == KEY_NO_EXIST && optional) { fits_clear_errmsg(); return true; }
    if (s != 0) { fitsDiagnostic(s); return false; }
    const std::string c(card, std::strlen(card));
    if (c.size() < 11 || c[8] != '=' || c[9] != ' ') return false;
    const auto raw = trim(c.substr(10));
    if (raw.empty() || raw.front() == '\'') return false;
    const auto token = trim(raw.substr(0, raw.find('/')));
    return integer ? validInteger(token) : validNumber(token);
}
// ==========================================
// Function: Validate image and science metadata after detector planning
// Method: Require two-dimensional pixels, Science WCS, and valid scaling cards.
// ==========================================
void validateRequired(fitsfile* f, ProductKind kind) {
    int status = 0, naxis = 0;
    fits_get_img_dim(f, &naxis, &status);
    if (status || naxis != 2) throw std::runtime_error("required NAXIS != 2");
    if (kind == ProductKind::Science) {
        for (const char* k : {"CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2",
                              "CD1_1", "CD1_2", "CD2_1", "CD2_2"})
            if (!nativeKey(f, k, false))
                throw std::runtime_error(std::string("required WCS has wrong FITS type: ") + k);
    }
    for (const char* k : {"BSCALE", "BZERO"})
        if (!nativeKey(f, k, false, true))
            throw std::runtime_error(std::string("invalid pixel scaling type: ") + k);
    if (!nativeKey(f, "BLANK", true, true))
        throw std::runtime_error("invalid BLANK type");
}

struct HeaderFailure : std::runtime_error { using std::runtime_error::runtime_error; };
// Same normal extraction as Neo: no pixel prescan, 16MiB read/write chunks.
// ==========================================
// Function: Stream an image into an uncompressed primary HDU
// Method: Preserve metadata and raw pixels with an archive-owned reusable buffer,
//         and write the resolved CCDNUM.
// ==========================================
void copyCurrentImage(fitsfile* input, const fs::path& output_path, bool relaxed,
                      const fs::path& source, int physical_hdu, int ccdnum,
                      std::vector<double>& buffer) {
    int status = 0, bitpix = 0, naxis = 0;
    long naxes[9] = {1,1,1,1,1,1,1,1,1};
    fits_get_img_param(input, 9, &bitpix, &naxis, naxes, &status);
    if (status) throw std::runtime_error("cannot read logical image parameters: " + fitsDiagnostic(status));
    if (naxis != 2) throw std::runtime_error("initializer only extracts two-dimensional HDUs");
    fitsfile* output = nullptr;
    try {
        const std::string name = "!" + output_path.string();
        fits_create_file(&output, name.c_str(), &status);
        if (status == 0) fits_create_img(output, bitpix, naxis, naxes, &status);
        if (status) throw std::runtime_error("cannot create uncompressed output: " + fitsDiagnostic(status));
        int count = 0;
        fits_get_hdrspace(input, &count, nullptr, &status);
        if (status) {
            const auto msg = fitsDiagnostic(status);
            if (!relaxed) throw HeaderFailure("cannot enumerate header: " + msg);
            throw std::runtime_error("cannot enumerate repaired header: " + msg);
        }
        for (int i = 1; i <= count; ++i) {
            char card[FLEN_CARD] = {};
            int rs = 0;
            fits_read_record(input, i, card, &rs);
            if (rs) {
                const auto msg = fitsDiagnostic(rs);
                if (!relaxed) throw HeaderFailure("cannot read header record: " + msg);
                std::cerr << "[init] " << source << " HDU=" << physical_hdu
                          << " DROP unreadable optional record " << i << ": " << msg << '\n';
                continue;
            }
            const std::string c(card, std::strlen(card));
            const std::string key = trim(c.substr(0, std::min<std::size_t>(8,c.size())));
            if (relaxed) {
                std::string padded = c;
                padded.resize(80, ' ');
                if (invalidOptionalCard(padded)) {
                    if (critical(key)) throw std::runtime_error("malformed critical header card " + key);
                    std::cerr << "[init] " << source << " HDU=" << physical_hdu
                              << " DROP malformed optional header card " << key << '\n';
                    continue;
                }
            }
            const int cls = fits_get_keyclass(card);
            if (cls <= TYP_CMPRS_KEY || cls == TYP_CKSUM_KEY) continue;
            int ws = 0;
            fits_write_record(output, card, &ws);
            if (!ws) continue;
            const auto msg = fitsDiagnostic(ws);
            if (!relaxed) throw HeaderFailure("cannot copy FITS header cards: " + msg);
            if (critical(key)) throw std::runtime_error("cannot copy required header " + key + ": " + msg);
            std::cerr << "[init] " << source << " HDU=" << physical_hdu
                      << " DROP rejected optional header " << key << ": " << msg << '\n';
        }
        fits_update_key(output, TINT, InitConfig::CCDNUM_KEYWORD, &ccdnum, nullptr, &status);
        if (status) throw std::runtime_error("cannot write detector identity: " + fitsDiagnostic(status));
        const auto [datatype, bytes_per_pixel] = imageDatatype(bitpix);
        LONGLONG total = 1;
        for (int a = 0; a < naxis; ++a) {
            if (naxes[a] <= 0 || total > LLONG_MAX / naxes[a])
                throw std::runtime_error("invalid FITS image axis/pixel count");
            total *= naxes[a];
        }
        const LONGLONG chunk = std::min(total,
            std::max<LONGLONG>(1, kCopyBufferBytes / bytes_per_pixel));
        const auto bufbytes = static_cast<std::size_t>(chunk) * bytes_per_pixel;
        const auto buffer_elements = (bufbytes + sizeof(double)-1) / sizeof(double);
        if (buffer.size() < buffer_elements) buffer.resize(buffer_elements);
        double nullvalue = 0;
        int anynull = 0;
        fits_set_bscale(input, 1.0, 0.0, &status);
        if (status == 0) fits_set_bscale(output, 1.0, 0.0, &status);
        for (LONGLONG first = 1; first <= total && status == 0;) {
            const LONGLONG n = std::min(chunk, total - first + 1);
            fits_read_img(input, datatype, first, n, &nullvalue, buffer.data(), &anynull, &status);
            if (status == 0) fits_write_img(output, datatype, first, n, buffer.data(), &status);
            first += n;
        }
        int cs = 0;
        fits_close_file(output, &cs);
        output = nullptr;
        if (status == 0) status = cs;
        if (status) throw std::runtime_error("cannot stream FITS pixels: " + fitsDiagnostic(status));
    } catch (...) { closeFits(output); throw; }
}

// Scan only raw 80-byte cards to avoid calling CFITSIO's vulnerable compressed
// HDU counter on untrusted metadata. No original image pixels are examined.
bool integerFrom(const std::map<std::string,std::string>& h, const std::string& key,
                 long long& value) {
    auto it = h.find(key);
    if (it == h.end() || !validInteger(it->second)) return false;
    try {
        std::size_t n = 0;
        value = std::stoll(it->second, &n);
        return n == it->second.size();
    } catch (...) { return false; }
}
bool checkedMul(std::uint64_t x, std::uint64_t y, std::uint64_t& out) {
    if (y && x > UINT64_MAX/y) return false;
    out = x*y;
    return true;
}
struct ScannedHeader {
    std::map<std::string,std::string> values;
    std::set<std::string> string_values;
    std::uint64_t bytes = 0;
    bool unsafe = false, sanitize = false;
};
ScannedHeader readHeader(std::ifstream& in, std::uint64_t offset, bool primary) {
    ScannedHeader h;
    in.clear();
    in.seekg(static_cast<std::streamoff>(offset));
    if (!in) throw std::runtime_error("cannot seek FITS header");
    bool ended = false;
    std::size_t idx = 0;
    for (unsigned b = 0; b < kMaxHeaderBlocks && !ended; ++b) {
        std::array<char, 2880> block{};
        in.read(block.data(), block.size());
        if (!in) throw std::runtime_error("truncated FITS header");
        for (int j = 0; j < 36; ++j, ++idx) {
            const std::string c(block.data()+j*80,80);
            const std::string key = trim(c.substr(0,8));
            if (idx == 0 && key != (primary ? "SIMPLE" : "XTENSION")) h.unsafe = true;
            if (key == "END") {
                if (c != std::string("END") + std::string(77, ' ')) h.sanitize = true;
                ended = true;
                break;
            }
            if (invalidOptionalCard(c)) {
                if (critical(key) || idx == 0) h.unsafe = true;
                else h.sanitize = true;
            }
            if (key.empty() || c[8] != '=') continue;
            std::string v = trim(c.substr(10));
            if (!v.empty() && v.front() == '\'') {
                h.string_values.insert(key);
                std::size_t close = v.find('\'',1);
                if (close != std::string::npos) v = trim(v.substr(1,close-1));
            } else {
                v = trim(v.substr(0,v.find('/')));
            }
            if (h.values.count(key) && critical(key)) h.unsafe = true;
            if (!h.values.count(key)) h.values[key] = v;
        }
        if (ended) h.bytes = (b+1)*kFitsBlock;
    }
    if (!ended) throw std::runtime_error("missing FITS END card");
    return h;
}
// ==========================================
// Function: Inspect physical HDUs without decoding image pixels
// Method: Read bounded FITS cards and retain extension and detector metadata.
// ==========================================
std::vector<RawHdu> scanRaw(const fs::path& source, bool& incomplete) {
    const auto size = fs::file_size(source);
    std::ifstream in(source, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open FITS source");
    std::uint64_t pos = 0;
    std::vector<RawHdu> hdus;
    incomplete = false;
    while (pos < size) {
      try {
        auto head = readHeader(in, pos, pos == 0);
        const auto& h = head.values;
        long long bitpix=0,naxis=0,pcount=0,gcount=1;
        if (!integerFrom(h,"BITPIX",bitpix) || !integerFrom(h,"NAXIS",naxis) ||
            naxis < 0 || naxis > 9 ||
            (bitpix!=8 && bitpix!=16 && bitpix!=32 && bitpix!=64 && bitpix!=-32 && bitpix!=-64))
            throw std::runtime_error("invalid physical BITPIX/NAXIS at byte " + std::to_string(pos));
        if (h.count("PCOUNT") && !integerFrom(h,"PCOUNT",pcount))
            throw std::runtime_error("invalid physical PCOUNT");
        if (h.count("GCOUNT") && !integerFrom(h,"GCOUNT",gcount))
            throw std::runtime_error("invalid physical GCOUNT");
        if (pcount < 0 || gcount <= 0) throw std::runtime_error("invalid physical PCOUNT/GCOUNT");
        std::uint64_t elements = naxis == 0 ? 0 : 1;
        for (int i = 1; i <= naxis; ++i) {
            long long n = 0;
            if (!integerFrom(h,"NAXIS"+std::to_string(i),n) || n < 0 ||
                !checkedMul(elements,static_cast<std::uint64_t>(n),elements))
                throw std::runtime_error("unreadable physical NAXISn at byte " + std::to_string(pos));
        }
        const bool table = h.count("XTENSION") &&
            (h.at("XTENSION") == "BINTABLE" || h.at("XTENSION") == "TABLE");
        std::uint64_t nbytes=0, tmp=0;
        if (elements > UINT64_MAX-static_cast<std::uint64_t>(pcount) ||
            !checkedMul(elements+static_cast<std::uint64_t>(pcount),
                        static_cast<std::uint64_t>(gcount),tmp) ||
            (!table && !checkedMul(tmp,static_cast<std::uint64_t>(std::abs(bitpix)/8),nbytes)))
            throw std::runtime_error("FITS physical byte-count overflow");
        if (table) nbytes=tmp;
        if (nbytes > UINT64_MAX-(kFitsBlock-1)) throw std::runtime_error("FITS padding overflow");
        const auto padded=(nbytes+kFitsBlock-1)/kFitsBlock*kFitsBlock;
        if (pos > size || head.bytes > size-pos || padded > size-pos-head.bytes)
            throw std::runtime_error("truncated FITS extension");
        RawHdu r;
        r.hdu=static_cast<int>(hdus.size())+1;
        r.offset=pos; r.header_length=head.bytes; r.total_length=head.bytes+padded;
        r.unsafe=head.unsafe; r.sanitize=head.sanitize;
        r.compressed=table && h.count("ZIMAGE") && h.at("ZIMAGE")=="T";
        long long dim=naxis;
        if (r.compressed) {
            r.image=true;
            if (!integerFrom(h,"ZNAXIS",dim) || dim!=2) r.unsafe=true;
            if (dim >= 0 && dim <= 9) {
                for (int a=1;a<=dim;++a) {
                    long long length=0, tile=0;
                    const auto k="ZNAXIS"+std::to_string(a);
                    if (!integerFrom(h,k,length) || length <= 0) { r.unsafe=true; continue; }
                    const auto tk="ZTILE"+std::to_string(a);
                    if (h.count(tk) && (!integerFrom(h,tk,tile) || tile<=0)) r.unsafe=true;
                    // Absent ZTILE is a legitimate CFITSIO default.
                }
            }
        } else {
            r.image=!table && naxis==2 &&
                    (pos==0 || (h.count("XTENSION") && h.at("XTENSION")=="IMAGE"));
        }
        r.naxis=static_cast<int>(dim);
        r.ccdnum_present = h.count(InitConfig::CCDNUM_KEYWORD) != 0;
        if (h.count("EXTNAME")) r.extname = h.at("EXTNAME");
        if (h.count("DET_ID")) r.detector_id = h.at("DET_ID");
        long long extver = 0;
        if (!head.string_values.count("EXTVER") && integerFrom(h, "EXTVER", extver)
            && extver > 0 && extver <= INT_MAX) r.extver = static_cast<int>(extver);
        long long ccd=0;
        if (!head.string_values.count(InitConfig::CCDNUM_KEYWORD) &&
            integerFrom(h,InitConfig::CCDNUM_KEYWORD,ccd) &&
            ccd>=INT_MIN && ccd<=INT_MAX) {
            r.has_ccdnum=true; r.ccdnum=static_cast<int>(ccd);
        }
        hdus.push_back(r);
        pos+=r.total_length;
      } catch (const std::exception& e) {
        if (hdus.empty()) throw;
        incomplete=true;
        std::cerr << "[init] " << source << " physical scan ended after " << hdus.size()
                  << " HDUs: " << e.what() << '\n';
        break;
      }
    }
    return hdus;
}

void copyRange(const fs::path& path, std::ofstream& out, std::uint64_t offset,
               std::uint64_t length) {
    std::ifstream in(path,std::ios::binary);
    if (!in) throw std::runtime_error("cannot reopen source file");
    in.seekg(static_cast<std::streamoff>(offset));
    if (!in) throw std::runtime_error("source seek failed");
    std::array<char,1024*1024> buf{};
    while (length) {
        auto n=static_cast<std::streamsize>(std::min<std::uint64_t>(length,buf.size()));
        in.read(buf.data(),n);
        if (in.gcount()!=n) throw std::runtime_error("truncated temporary slice input");
        out.write(buf.data(),n);
        if (!out) throw std::runtime_error("temporary FITS write failed");
        length-=static_cast<std::uint64_t>(n);
    }
}
void sanitizedHdu(const fs::path& source,std::ofstream& out,const PlannedImage& plan) {
    std::ifstream in(source,std::ios::binary);
    if (!in) throw std::runtime_error("cannot read damaged header");
    in.seekg(static_cast<std::streamoff>(plan.offset));
    if (!in) throw std::runtime_error("cannot seek damaged header");
    std::vector<std::array<char,80>> cards;
    bool ended=false;
    std::size_t index=0;
    for (std::uint64_t off=0;off<plan.header_length && !ended;off+=kFitsBlock) {
        std::array<char,2880> block{};
        in.read(block.data(),block.size());
        if (!in) throw std::runtime_error("short source header");
        for (int j=0;j<36;++j,++index) {
            std::string card(block.data()+j*80,80);
            const auto key=trim(card.substr(0,8));
            if (index==0 && key!=(plan.hdu==1?"SIMPLE":"XTENSION"))
                throw std::runtime_error("damaged first mandatory HDU header card");
            if (key=="END") { ended=true; break; }
            if (invalidOptionalCard(card)) {
                if (critical(key) || index==0)
                    throw std::runtime_error("invalid critical FITS card "+key);
                std::cerr << "[init] " << source << " HDU=" << plan.hdu
                          << " DROP malformed optional card " << index+1
                          << " key=" << key << '\n';
                continue;
            }
            std::array<char,80> c{};
            std::copy(card.begin(),card.end(),c.begin());
            cards.push_back(c);
        }
    }
    if (!ended) throw std::runtime_error("temporary FITS missing END");
    std::array<char,80> last{};
    last.fill(' ');
    std::memcpy(last.data(),"END",3);
    cards.push_back(last);
    for (std::size_t base=0;base<cards.size();base+=36) {
        std::array<char,2880> block{};
        block.fill(' ');
        for (std::size_t j=0;j<36 && base+j<cards.size();++j)
            std::copy(cards[base+j].begin(),cards[base+j].end(),block.data()+j*80);
        out.write(block.data(),block.size());
        if (!out) throw std::runtime_error("sanitized FITS header write failed");
    }
    copyRange(source,out,plan.offset+plan.header_length,plan.total_length-plan.header_length);
}
void emptyPrimary(std::ofstream& out) {
    std::array<char,2880> block{};
    block.fill(' ');
    const char* cards[]={"SIMPLE  =                    T","BITPIX  =                    8",
                         "NAXIS   =                    0","EXTEND  =                    T","END"};
    for (std::size_t i=0;i<5;++i) std::memcpy(block.data()+i*80,cards[i],std::strlen(cards[i]));
    out.write(block.data(),block.size());
}

// ==========================================
// Function: Decode a positive physical detector identifier
// Method: Accept decimal integer text within the pipeline's integer range.
// ==========================================
int detectorNumber(const std::string& value) {
    if (!validInteger(value)) return 0;
    try {
        const long long number = std::stoll(value);
        if (number > 0 && number <= INT_MAX) return static_cast<int>(number);
    } catch (const std::exception&) {}
    return 0;
}

// ==========================================
// Function: Resolve a stable detector identity for one image
// Method: Prefer CCDNUM, then DET_ID, DETnn names, and EXTVER.
// ==========================================
int detectorIdentity(const RawHdu& hdu) {
    if (hdu.ccdnum_present) return hdu.has_ccdnum && hdu.ccdnum > 0 ? hdu.ccdnum : 0;
    if (!hdu.detector_id.empty()) return detectorNumber(hdu.detector_id);
    const auto separator = hdu.extname.find('.');
    if (hdu.extname.compare(0, 3, "DET") == 0)
        return detectorNumber(hdu.extname.substr(3, separator - 3));
    if (hdu.extver > 0) return hdu.extver;
    return 0;
}

// ==========================================
// Function: Match one image to an internal extension selector
// Method: Bypass a detector's only image, otherwise match FITS extension number,
//         full EXTNAME, or its dot-delimited layer name. Empty disables filtering.
// ==========================================
bool matchesExtension(const RawHdu& hdu, const InitConfig::ExtensionSelector& selector,
                      bool single_detector_image) {
    if (single_detector_image) return true;
    if (const auto* number = std::get_if<int>(&selector)) return hdu.hdu - 1 == *number;
    const auto& name = std::get<std::string>(selector);
    if (name.empty() || hdu.extname == name) return true;
    const auto separator = hdu.extname.rfind('.');
    return separator != std::string::npos && hdu.extname.substr(separator + 1) == name;
}

// ==========================================
// Function: Plan selected image outputs from physical HDU metadata
// Method: Count layers by detector, bypass selectors for single-layer detectors,
//         then deduplicate selected images and retain the HDU salvage path.
// ==========================================
std::vector<PlannedImage> makePlans(const fs::path& source,
        const ExtractionRequest& request, const fs::path& stage,
        const std::vector<RawHdu>& hdus, bool isolated, int& skipped) {
    std::string stem = request.output_stem;
    if (stem.empty()) stem = request.kind == ProductKind::DqMask
                                ? dqOutputStem(source) : archiveStem(source);
    std::map<int, std::size_t> detector_image_counts;
    for (const auto& hdu : hdus) {
        if (!hdu.image) continue;
        const int ccdnum = detectorIdentity(hdu);
        if (ccdnum > 0) ++detector_image_counts[ccdnum];
    }
    std::set<int> numbers;
    std::vector<PlannedImage> plans;
    for (const auto& hdu : hdus) {
        if (!hdu.image) continue;
        const int ccdnum = detectorIdentity(hdu);
        const bool single_detector_image = ccdnum > 0 && detector_image_counts.at(ccdnum) == 1;
        if (!matchesExtension(hdu, request.extension, single_detector_image)) continue;
        if (hdu.unsafe || hdu.naxis != 2 || ccdnum <= 0) {
            ++skipped;
            std::cerr << "[init] " << source << " HDU=" << hdu.hdu
                      << " SKIP unsafe structure, axes or detector identity\n";
            continue;
        }
        if (!numbers.insert(ccdnum).second) {
            ++skipped;
            std::cerr << "[init] " << source << " HDU=" << hdu.hdu
                      << " SKIP duplicate CCDNUM=" << ccdnum << '\n';
            continue;
        }
        const auto filename = stem + "_" + std::to_string(ccdnum) + ".fits";
        plans.push_back({hdu.hdu, ccdnum, request.final_directory / filename,
                         stage / filename, isolated, hdu.sanitize,
                         hdu.offset, hdu.header_length, hdu.total_length, hdu.extname});
    }
    return plans;
}

// ==========================================
// Function: Check whether a published image can satisfy a resume request
// Method: Require an uncompressed primary image with matching CCDNUM and EXTNAME.
// ==========================================
bool validateOutput(const PlannedImage& plan) {
    fitsfile* f=nullptr;
    int status=0,naxis=0;
    fits_open_file(&f,plan.final_path.string().c_str(),READONLY,&status);
    if (status) { fitsDiagnostic(status); closeFits(f); return false; }
    fits_get_img_dim(f,&naxis,&status);
    int compressed=status==0?fits_is_compressed_image(f,&status):0;
    if (status || naxis!=2 || compressed || !nativeKey(f,InitConfig::CCDNUM_KEYWORD,true)) {
        closeFits(f); return false;
    }
    int ccd=0;
    fits_read_key(f,TINT,InitConfig::CCDNUM_KEYWORD,&ccd,nullptr,&status);
    if (!status && !plan.extname.empty()) {
        char extname[FLEN_VALUE] = {};
        fits_read_key(f, TSTRING, "EXTNAME", extname, nullptr, &status);
        if (!status && plan.extname != extname) status = BAD_KEYCHAR;
    }
    closeFits(f);
    return status==0 && ccd==plan.ccdnum;
}
// ==========================================
// Function: Extract one planned image using the shared reader or a repair slice
// Method: Validate required cards, stream through the shared pixel buffer, and
//         clean temporary slices.
// ==========================================
void extractOne(const fs::path& source,const PlannedImage& plan,ProductKind kind,
                const fs::path& stage,fitsfile* original,std::vector<double>& buffer) {
    fitsfile* f=original;
    fs::path slice;
    if (plan.isolated) {
        slice=stage/(".fq_raw_hdu_"+std::to_string(plan.hdu)+".fits");
        {
            std::ofstream out(slice,std::ios::binary|std::ios::trunc);
            if (!out) throw std::runtime_error("cannot create temporary isolated HDU");
            if (plan.hdu!=1) emptyPrimary(out);
            if (plan.sanitize) sanitizedHdu(source,out,plan);
            else copyRange(source,out,plan.offset,plan.total_length);
            out.close();
            if (!out) throw std::runtime_error("cannot finalize temporary isolated HDU");
        }
        int status=0,type=0;
        fits_open_file(&f,slice.string().c_str(),READONLY,&status);
        if (!status) fits_movabs_hdu(f,plan.hdu==1?1:2,&type,&status);
        if (status || type!=IMAGE_HDU) {
            auto msg=fitsDiagnostic(status);
            closeFits(f);
            std::error_code ec; fs::remove(slice,ec);
            throw std::runtime_error("cannot open isolated HDU: "+msg);
        }
    } else {
        int type=0,s=0;
        fits_movabs_hdu(f,plan.hdu,&type,&s);
        if (s || type!=IMAGE_HDU)
            throw std::runtime_error("cannot revisit planned image HDU: "+fitsDiagnostic(s));
    }
    try {
        validateRequired(f,kind);
        try { copyCurrentImage(f,plan.staged_path,plan.sanitize,source,plan.hdu,plan.ccdnum,buffer); }
        catch (const HeaderFailure& e) {
            std::cerr << "[init] " << source << " HDU=" << plan.hdu
                      << " retry optional-header copy: " << e.what() << '\n';
            fits_clear_errmsg();
            copyCurrentImage(f,plan.staged_path,true,source,plan.hdu,plan.ccdnum,buffer);
        }
        if (plan.isolated) {
            closeFits(f);
            std::error_code ec; fs::remove(slice,ec);
        }
    } catch (...) {
        if (plan.isolated) {
            closeFits(f);
            std::error_code ec; fs::remove(slice,ec);
        }
        throw;
    }
}
// ==========================================
// Function: Prepare one product for shared source-order extraction
// Method: Mark reusable images and create the product's staging and final roots.
// ==========================================
bool prepareProduct(const ExtractionRequest& request, std::vector<PlannedImage>& plans,
        const fs::path& staging_directory, ExistingPolicy policy, ExtractionResult& result) {
    try {
        if (plans.empty()) throw std::runtime_error("no extractable images match the requested extension");
        result.resumed = true;
        for (auto& plan : plans) {
            if (policy == ExistingPolicy::Resume && fs::exists(plan.final_path)
                && validateOutput(plan)) {
                plan.state = ImageState::Available;
            } else {
                result.resumed = false;
            }
        }
        fs::create_directories(staging_directory);
        fs::create_directories(request.final_directory);
        return true;
    } catch (const std::exception& e) {
        result.error = e.what();
        return false;
    }
}

// ==========================================
// Function: Commit one product after shared source-order pixel extraction
// Method: Rename staged images and collect available paths in product HDU order.
// ==========================================
void commitProduct(const fs::path& source, std::vector<PlannedImage>& plans,
                   ExtractionResult& result) {
    for (auto& plan : plans) {
        if (plan.state == ImageState::Staged) {
            if (std::rename(plan.staged_path.c_str(), plan.final_path.c_str()) != 0) {
                ++result.skipped_hdus;
                plan.state = ImageState::Failed;
                std::cerr << "[init] " << source << " HDU=" << plan.hdu
                          << " SKIP commit " << plan.final_path << ": " << std::strerror(errno) << '\n';
            } else {
                plan.state = ImageState::Available;
            }
        }
        if (plan.state == ImageState::Available) result.output_paths.push_back(plan.final_path);
    }
    result.success = !result.output_paths.empty();
    if (!result.success) result.error = "all planned HDUs failed extraction";
}
} // namespace

// ==========================================
// Function: Recognize configured and ordinary FITS archive suffixes
// Method: Require the same suffix rule used to derive output exposure stems.
// ==========================================
bool isArchive(const fs::path& source) {
    const auto name = source.filename().string();
    for (const std::string suffix : {InitConfig::ARCHIVE_SUFFIX, ".fits"})
        if (!suffix.empty() && name.size() > suffix.size()
            && name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0) return true;
    return false;
}

// ==========================================
// Function: Derive a supported archive's exposure name
// Method: Remove the configured suffix first, then the ordinary .fits suffix.
// ==========================================
std::string archiveStem(const fs::path& source) {
    const auto name = source.filename().string();
    for (const std::string suffix : {InitConfig::ARCHIVE_SUFFIX, ".fits"})
        if (!suffix.empty() && name.size() > suffix.size()
            && name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0)
            return name.substr(0, name.size() - suffix.size());
    throw std::runtime_error("archive suffix mismatch: " + source.string());
}

// ==========================================
// Function: Map the exposure name of a separate DQ archive
// Method: Apply the configured DQ-to-Science stem replacement.
// ==========================================
std::string dqOutputStem(const fs::path& source) {
    auto stem = archiveStem(source);
    replaceAll(stem, InitConfig::DQ_STEM_REPLACE_FROM, InitConfig::DQ_STEM_REPLACE_TO);
    return stem;
}

// ==========================================
// Function: Extract several selected products through one archive reader
// Method: Preflight all products, extract pending images in ascending physical
//         HDU order through one reader, then publish each product's ordered set.
// ==========================================
std::vector<ExtractionResult> extractArchive(const fs::path& source,
        const std::vector<ExtractionRequest>& requests, const fs::path& staging_directory,
        ExistingPolicy policy) {
    std::vector<ExtractionResult> results(requests.size());
    if (requests.empty()) return results;
    fitsfile* input = nullptr;
    try {
        bool incomplete = false;
        const auto hdus = scanRaw(source, incomplete);
        const bool salvage = incomplete || std::any_of(hdus.begin(), hdus.end(),
            [](const RawHdu& hdu) { return hdu.unsafe || hdu.sanitize; });
        std::vector<std::vector<PlannedImage>> plans;
        std::vector<int> skipped(requests.size(), incomplete ? 1 : 0);
        std::set<fs::path> destinations;
        for (std::size_t index = 0; index < requests.size(); ++index) {
            if (requests[index].final_directory.empty())
                throw std::runtime_error("extraction destination must not be empty");
            if (const auto* number = std::get_if<int>(&requests[index].extension))
                if (*number < 0) throw std::runtime_error("extension number must be non-negative");
            plans.push_back(makePlans(source, requests[index],
                staging_directory / std::to_string(index), hdus, salvage, skipped[index]));
            for (const auto& plan : plans.back()) {
                if (!destinations.insert(fs::absolute(plan.final_path).lexically_normal()).second)
                    throw std::runtime_error("selected products share an output path: " + plan.final_path.string());
                if (policy == ExistingPolicy::Fail && fs::exists(plan.final_path))
                    throw std::runtime_error("output already exists: " + plan.final_path.string());
            }
        }
        if (!salvage) {
            int status = 0;
            fits_open_file(&input, source.string().c_str(), READONLY, &status);
            if (status) throw std::runtime_error("cannot open archive: " + fitsDiagnostic(status));
        }
        std::vector<bool> prepared(requests.size(), false);
        std::vector<ImageTask> image_tasks;
        for (std::size_t index = 0; index < requests.size(); ++index) {
            results[index].skipped_hdus = skipped[index];
            prepared[index] = prepareProduct(requests[index], plans[index],
                staging_directory / std::to_string(index), policy, results[index]);
            if (!prepared[index]) continue;
            for (std::size_t image = 0; image < plans[index].size(); ++image) {
                if (plans[index][image].state == ImageState::Pending)
                    image_tasks.push_back({index, image});
            }
        }
        std::stable_sort(image_tasks.begin(), image_tasks.end(),
            [&plans](const ImageTask& first, const ImageTask& second) {
                return plans[first.request_index][first.image_index].hdu
                       < plans[second.request_index][second.image_index].hdu;
            });
        std::vector<double> pixel_buffer;
        for (const auto& task : image_tasks) {
            auto& plan = plans[task.request_index][task.image_index];
            try {
                extractOne(source, plan, requests[task.request_index].kind,
                           staging_directory / std::to_string(task.request_index), input, pixel_buffer);
                plan.state = ImageState::Staged;
            } catch (const std::exception& error) {
                ++results[task.request_index].skipped_hdus;
                plan.state = ImageState::Failed;
                std::cerr << "[init] " << source << " HDU=" << plan.hdu
                          << " SKIP: " << error.what() << '\n';
                fits_clear_errmsg();
                std::error_code ec;
                fs::remove(plan.staged_path, ec);
            }
        }
        closeFits(input);
        for (std::size_t index = 0; index < requests.size(); ++index)
            if (prepared[index]) commitProduct(source, plans[index], results[index]);
    } catch (const std::exception& error) {
        closeFits(input);
        for (auto& result : results) result.error = error.what();
    }
    std::error_code ec;
    fs::remove_all(staging_directory, ec);
    return results;
}

// ==========================================
// Function: Preserve the existing one-product extraction entry point
// Method: Delegate with an unrestricted selector to the shared reader.
// ==========================================
ExtractionResult extractArchive(const fs::path& source, ProductKind kind,
        const fs::path& final_directory, const fs::path& staging_directory,
        ExistingPolicy policy) {
    return extractArchive(source, {{kind, std::string{}, final_directory, {}}},
                          staging_directory, policy).front();
}
} // namespace fqinit
