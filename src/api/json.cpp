// JSON for the API, by hand: a writer for responses and a reader for the flat options object. A dependency (a JSON
// library) would be the first in the library besides doctest; the subset needed here is small.
#include "cppmath/api/api.hpp"
#include <cctype>
#include <cstdio>
#include <stdexcept>

namespace cppmath {
namespace api {

std::string json_string(const std::string& text) {
    std::string out = "\"";
    for (const char c : text) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (static_cast<unsigned char>(c) < 0x20) {   // other control characters as \u00XX
                    char buf[8];
                    std::snprintf(buf, sizeof buf, "\\u%04x", static_cast<unsigned>(static_cast<unsigned char>(c)));
                    out += buf;
                } else {
                    out += c;   // UTF-8 bytes pass through: JSON text is UTF-8
                }
        }
    }
    return out + "\"";
}

namespace {
std::string json_steps(const std::vector<core::Step>& steps) {
    std::string out = "[";
    for (std::size_t i = 0; i < steps.size(); ++i) {
        const core::Step& s = steps[i];
        out += (i ? "," : "") + std::string("{\"title\":") + json_string(s.title) + ",\"latex\":" + json_string(s.latex) +
               ",\"detail\":" + json_string(s.detail) + ",\"substeps\":" + json_steps(s.substeps) + "}";
    }
    return out + "]";
}
} // namespace

std::string Response::toJson() const {
    std::string notes_json = "[";
    for (std::size_t i = 0; i < notes.size(); ++i) notes_json += (i ? "," : "") + json_string(notes[i]);
    notes_json += "]";
    return std::string("{\"ok\":") + (ok ? "true" : "false") + ",\"input_latex\":" + json_string(input_latex) +
           ",\"answer_latex\":" + json_string(answer_latex) + ",\"complex_latex\":" + json_string(complex_latex) + ",\"method\":" + json_string(method) +
           ",\"notes\":" + notes_json + ",\"steps\":" + json_steps(steps) + ",\"error\":" + json_string(error) + "}";
}

// ---- reading the options: a flat object of strings, numbers, booleans and arrays of strings ---------------------

namespace {
class Reader {
public:
    explicit Reader(const std::string& text) : s_(text) {}

    Options object() {
        Options out;
        space();
        if (at_end()) return out;   // "" means no options
        expect('{');
        space();
        if (peek() == '}') return ++i_, finish(out);
        while (true) {
            space();
            const std::string key = string();
            space();
            expect(':');
            space();
            assign(out, key);
            space();
            if (peek() == ',') {
                ++i_;
                continue;
            }
            expect('}');
            return finish(out);
        }
    }

private:
    Options& finish(Options& out) {
        space();
        if (!at_end()) fail("text after the object");
        return out;
    }

    void assign(Options& out, const std::string& key) {
        if (key == "assumptions") {
            out.assumptions = strings();
        } else if (key == "order") {
            const double v = number();
            if (v < 0 || v > 50 || v != static_cast<unsigned>(v)) fail("order must be a whole number from 0 to 50");
            out.order = static_cast<unsigned>(v);
        } else if (key == "var" || key == "point" || key == "side" || key == "lower" || key == "upper" || key == "syntax" || key == "domain") {
            std::string v = peek() == '"' ? string() : number_text();   // bounds and points may come as numbers
            if (key == "var") out.var = v;
            else if (key == "point") out.point = v;
            else if (key == "side") out.side = v;
            else if (key == "syntax") out.syntax = v;
            else if (key == "domain") out.domain = v;
            else if (key == "lower") out.lower = v;
            else out.upper = v;
        } else {
            skip_value();   // unknown keys are ignored, so the UI can send more than this version reads
        }
    }

    std::vector<std::string> strings() {
        std::vector<std::string> out;
        expect('[');
        space();
        if (peek() == ']') return ++i_, out;
        while (true) {
            space();
            out.push_back(string());
            space();
            if (peek() == ',') {
                ++i_;
                continue;
            }
            expect(']');
            return out;
        }
    }

    std::string string() {
        expect('"');
        std::string out;
        while (!at_end() && peek() != '"') {
            char c = s_[i_++];
            if (c != '\\') {
                out += c;
                continue;
            }
            if (at_end()) fail("unfinished escape");
            c = s_[i_++];
            switch (c) {
                case 'n': out += '\n'; break;
                case 't': out += '\t'; break;
                case 'r': out += '\r'; break;
                case 'b': out += '\b'; break;
                case 'f': out += '\f'; break;
                case 'u': {   // \uXXXX, written out as UTF-8 (no surrogate pairs: not needed for option values)
                    if (i_ + 4 > s_.size()) fail("short \\u escape");
                    const unsigned code = static_cast<unsigned>(std::stoul(s_.substr(i_, 4), nullptr, 16));
                    i_ += 4;
                    if (code < 0x80) out += static_cast<char>(code);
                    else if (code < 0x800) out += static_cast<char>(0xC0 | (code >> 6)), out += static_cast<char>(0x80 | (code & 0x3F));
                    else out += static_cast<char>(0xE0 | (code >> 12)), out += static_cast<char>(0x80 | ((code >> 6) & 0x3F)),
                         out += static_cast<char>(0x80 | (code & 0x3F));
                    break;
                }
                default: out += c;   // \" \\ \/
            }
        }
        expect('"');
        return out;
    }

    std::string number_text() {
        const std::size_t start = i_;
        while (!at_end() && (std::isdigit(static_cast<unsigned char>(peek())) || std::string("+-.eE").find(peek()) != std::string::npos)) ++i_;
        if (i_ == start) fail("expected a value");
        return s_.substr(start, i_ - start);
    }
    double number() {
        const std::string t = number_text();
        try {
            return std::stod(t);
        } catch (const std::exception&) {
            fail("not a number: " + t);
        }
        return 0;
    }

    void skip_value() {
        if (peek() == '"') return void(string());
        if (peek() == '[') {
            int depth = 0;
            do {
                if (peek() == '"') {
                    string();
                    continue;
                }
                if (peek() == '[') ++depth;
                if (peek() == ']') --depth;
                ++i_;
            } while (!at_end() && depth > 0);
            return;
        }
        if (peek() == '{') fail("nested objects aren't accepted");
        for (const char* word : {"true", "false", "null"})
            if (s_.compare(i_, std::char_traits<char>::length(word), word) == 0) return void(i_ += std::char_traits<char>::length(word));
        number_text();
    }

    void space() {
        while (!at_end() && std::isspace(static_cast<unsigned char>(peek()))) ++i_;
    }
    bool at_end() const { return i_ >= s_.size(); }
    char peek() const { return at_end() ? '\0' : s_[i_]; }
    void expect(char c) {
        if (peek() != c) fail(std::string("expected '") + c + "'");
        ++i_;
    }
    [[noreturn]] void fail(const std::string& why) const {
        throw std::invalid_argument("options: " + why + " at character " + std::to_string(i_ + 1));
    }

    const std::string& s_;
    std::size_t i_ = 0;
};
} // namespace

Options parse_options(const std::string& json) { return Reader(json).object(); }

} // namespace api
} // namespace cppmath
