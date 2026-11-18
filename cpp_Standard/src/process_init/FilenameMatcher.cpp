#include "process_init/FilenameMatcher.hpp"

#include <cctype>
#include <stdexcept>
#include <utility>

namespace fqinit {

// ==========================================
// Class: Parse one filename expression with positional syntax diagnostics
// Method: Use recursive descent with primary, AND, and OR precedence levels.
// ==========================================
class FilenameMatcher::Parser {
public:
    // ==========================================
    // Function: Bind the expression and destination node storage
    // Method: Keep parsing state local to this compilation.
    // ==========================================
    Parser(std::string_view expression, std::vector<Node>& nodes)
        : expression_(expression), nodes_(nodes) {}

    // ==========================================
    // Function: Parse a complete filename expression
    // Method: Require all input to be consumed after the outer OR expression.
    // ==========================================
    std::size_t parse() {
        const auto root = parseOr();
        skipWhitespace();
        if (position_ != expression_.size()) fail("unexpected trailing input");
        return root;
    }

private:
    // ==========================================
    // Function: Skip whitespace between expression tokens
    // Method: Advance over unsigned-character whitespace outside quoted strings.
    // ==========================================
    void skipWhitespace() {
        while (position_ < expression_.size()
               && std::isspace(static_cast<unsigned char>(expression_[position_]))) {
            ++position_;
        }
    }

    // ==========================================
    // Function: Consume an expected operator or parenthesis
    // Method: Skip inter-token whitespace and compare the complete token.
    // ==========================================
    bool consume(std::string_view token) {
        skipWhitespace();
        if (expression_.substr(position_, token.size()) != token) return false;
        position_ += token.size();
        return true;
    }

    // ==========================================
    // Function: Report a filename-expression syntax error
    // Method: Include the one-based expression column in an invalid-argument error.
    // ==========================================
    [[noreturn]] void fail(const std::string& message) const {
        throw std::invalid_argument("filename_match at column "
                                    + std::to_string(position_ + 1) + ": " + message);
    }

    // ==========================================
    // Function: Parse OR expressions
    // Method: Join higher-precedence AND expressions from left to right.
    // ==========================================
    std::size_t parseOr() {
        auto left = parseAnd();
        while (consume("||")) {
            const auto right = parseAnd();
            nodes_.push_back({Operation::Or, {}, left, right});
            left = nodes_.size() - 1;
        }
        return left;
    }

    // ==========================================
    // Function: Parse AND expressions
    // Method: Join quoted or parenthesized primaries from left to right.
    // ==========================================
    std::size_t parseAnd() {
        auto left = parsePrimary();
        while (consume("&&")) {
            const auto right = parsePrimary();
            nodes_.push_back({Operation::And, {}, left, right});
            left = nodes_.size() - 1;
        }
        return left;
    }

    // ==========================================
    // Function: Parse a substring or parenthesized expression
    // Method: Decode nonempty quoted literals with quote/backslash escapes and
    //         recursively parse explicitly grouped expressions.
    // ==========================================
    std::size_t parsePrimary() {
        if (consume("(")) {
            const auto root = parseOr();
            if (!consume(")")) fail("expected ')'");
            return root;
        }
        if (position_ == expression_.size()
            || (expression_[position_] != '"' && expression_[position_] != '\'')) {
            fail("expected a quoted substring or '('");
        }
        const char quote = expression_[position_++];
        std::string token;
        while (position_ < expression_.size()) {
            char character = expression_[position_++];
            if (character == quote) {
                if (token.empty()) fail("substring must not be empty");
                nodes_.push_back({Operation::Substring, std::move(token), 0, 0});
                return nodes_.size() - 1;
            }
            if (character == '\\') {
                if (position_ == expression_.size()) fail("incomplete escape");
                character = expression_[position_++];
                if (character != quote && character != '\\') {
                    fail("only the matching quote and backslash may be escaped");
                }
            }
            token += character;
        }
        fail("unterminated quoted substring");
    }

    std::string_view expression_;
    std::vector<Node>& nodes_;
    std::size_t position_ = 0;
};

// ==========================================
// Function: Compile one filename selection expression
// Method: Store owned substring nodes after a complete syntax-checked parse.
// ==========================================
FilenameMatcher::FilenameMatcher(std::string_view expression) {
    root_ = Parser(expression, nodes_).parse();
}

// ==========================================
// Function: Match one basename against the compiled expression
// Method: Evaluate the root using case-sensitive literal substring searches.
// ==========================================
bool FilenameMatcher::matches(std::string_view basename) const {
    return evaluate(root_, basename);
}

// ==========================================
// Function: Evaluate one compiled expression node
// Method: Short-circuit AND/OR children and search substring leaves literally.
// ==========================================
bool FilenameMatcher::evaluate(std::size_t index, std::string_view basename) const {
    const auto& node = nodes_[index];
    switch (node.operation) {
        case Operation::Substring:
            return basename.find(node.token) != std::string_view::npos;
        case Operation::And:
            return evaluate(node.left, basename) && evaluate(node.right, basename);
        case Operation::Or:
            return evaluate(node.left, basename) || evaluate(node.right, basename);
    }
    throw std::logic_error("invalid filename matcher operation");
}

}  // namespace fqinit
