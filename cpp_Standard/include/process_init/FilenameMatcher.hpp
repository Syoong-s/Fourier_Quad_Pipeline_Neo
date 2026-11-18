#ifndef FQ_INIT_FILENAME_MATCHER_HPP
#define FQ_INIT_FILENAME_MATCHER_HPP

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace fqinit {

// ==========================================
// Class: Compile and evaluate archive basename selection expressions
// Method: Parse quoted substrings, &&, ||, and parentheses into an immutable
//         expression tree and evaluate it with short-circuit boolean logic.
// ==========================================
class FilenameMatcher {
public:
    explicit FilenameMatcher(std::string_view expression);
    bool matches(std::string_view basename) const;

private:
    enum class Operation { Substring, And, Or };
    struct Node {
        Operation operation;
        std::string token;
        std::size_t left;
        std::size_t right;
    };
    class Parser;

    bool evaluate(std::size_t index, std::string_view basename) const;

    std::vector<Node> nodes_;
    std::size_t root_;
};

}  // namespace fqinit

#endif
