#include "read_input.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "source_base/formatter.h"
#include "source_base/tool_quit.h"

namespace ModuleIO
{

std::string longstring(const std::vector<std::string>& words)
{
    return FmtCore::join(" ", words);
}

namespace
{
const std::array<std::string, 7> true_literals = {"true", "1", "t", "yes", "y", "on", ".true."};
const std::array<std::string, 7> false_literals = {"false", "0", "f", "no", "n", "off", ".false."};
} // namespace

// A scalar token is only valid when it is consumed completely: std::stoi alone
// accepts numeric prefixes such as "1junk" and throws std::out_of_range on an
// overflowing value.
bool is_integer_token(const std::string& token)
{
    size_t consumed = 0;
    try
    {
        std::stoi(token, &consumed);
    }
    catch (const std::exception&)
    {
        return false;
    }
    return consumed == token.size();
}

bool is_boolean_token(const std::string& token)
{
    const std::string lower = FmtCore::lower(token);
    return std::find(true_literals.begin(), true_literals.end(), lower) != true_literals.end()
           || std::find(false_literals.begin(), false_literals.end(), lower) != false_literals.end();
}

bool assume_as_boolean(const std::string& val)
{
    const std::string val_ = FmtCore::lower(val);

    const std::array<std::string, 7>& t_ = true_literals;
    const std::array<std::string, 7>& f_ = false_literals;
    // This will work because std::array<T, N>::size() is a constexpr function
    // Ouch it is of C++17 standard...
    // static_assert(t_.size() == f_.size(), "t_ and f_ must have the same lengths");
#ifdef __DEBUG // C++11 can do this
    assert(t_.size() == f_.size());
#endif

    if (std::find(t_.begin(), t_.end(), val_) != t_.end())
    {
        return true;
    }
    else if (std::find(f_.begin(), f_.end(), val_) != f_.end())
    {
        return false;
    }
    else
    {
        std::string warnmsg = "Bad boolean parameter ";
        warnmsg.append(val);
        warnmsg.append(", please check the input parameters in file INPUT");
        ModuleBase::WARNING_QUIT("Input", warnmsg);
    }
}

std::string to_dir(const std::string& str)
{
    std::string str_dir = str;
    if (str_dir.empty())
    {
        return "./";
    }
    else if (str_dir.back() != '/')
    {
        str_dir += "/";
    }
    
    return str_dir;
}

void read_information(std::stringstream& ifs, std::vector<std::string>& output, const std::string& delimiters)
{
    std::string line;
    getline(ifs, line);

    std::istringstream iss(line);
    std::string word;
    while (iss >> word)
    {
        if (delimiters.find(word[0]) != std::string::npos || (word == "//" && !output.empty()))
        {
            break;
        }
        output.push_back(word);
    }
}

bool filter_nonascii_and_comment(std::ifstream& ifs,
                       std::stringstream& out_ascii_stream)
{
    if (!ifs.is_open()) 
    {
        if (!ifs) return false;
    }

    std::streampos old_pos = ifs.tellg();
    ifs.clear();
    ifs.seekg(0, std::ios::beg);

    char c = '\0';
    while (ifs.get(c)) 
    {
        // If comment start, skip until end of line (but keep the newline)
        if (c == '#') 
        {
            char d = '\0';
            bool newline_found = false;
            while (ifs.get(d)) 
            {
                if (d == '\n' || d == '\r') 
                {
                    // preserve line break in output
                    out_ascii_stream.put('\n');
                    // If CRLF, consume the LF after CR (already wrote a single '\n')
                    if (d == '\r' && ifs.peek() == '\n') 
                    {
                        ifs.get(d); // consume '\n'
                    }
                    newline_found = true;
                    break;
                }
            }
            if (!newline_found) 
            {
                // reached EOF while skipping comment
                break;
            }
            continue;
        }

        unsigned char uc = static_cast<unsigned char>(c);
        if (uc <= 0x7F) 
        {
            // ASCII character
            out_ascii_stream.put(c);
        }
        else 
        {
            // replace non-ASCII with space character
            out_ascii_stream.put(' ');
        }
    }

    // recover ifstream state and position
    ifs.clear();
    ifs.seekg(old_pos, std::ios::beg);

    return true;
}

std::string nofound_str(std::vector<std::string> init_chgs, const std::string& str)
{
    std::string warningstr = "The parameter ";
    warningstr.append(str);
    warningstr.append(" must be ");
    for(int i = 0; i < init_chgs.size(); i++)
    {
        warningstr.append("'");
        warningstr.append(init_chgs[i]);
        warningstr.append("'");
        if(i < init_chgs.size() - 2)
        {
            warningstr.append(", ");
        }
        else if(i == init_chgs.size() - 2)
        {
            warningstr.append(" or ");
        }
    }
    warningstr.append("!");

    return warningstr;
}
} // namespace ModuleIO
