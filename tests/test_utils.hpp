#pragma once

#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

namespace testutil {

// Numeric CSV table with a header row
struct Csv {
  std::vector<std::string> header;
  std::vector<std::vector<double>> rows;
  int col(const std::string& name) const {
    for (std::size_t i = 0; i < header.size(); ++i)
      if (header[i] == name) return static_cast<int>(i);
    throw std::runtime_error("column not found: " + name);
  }
};

// Reads a numeric CSV file; non-numeric cells become NaN
inline Csv read_csv(const std::string& path) {
  std::ifstream f(path);
  if (!f) throw std::runtime_error("cannot open " + path);
  Csv csv;
  std::string line;
  auto chomp = [](std::string& l) { if (!l.empty() && l.back() == '\r') l.pop_back(); };  // CRLF files
  std::getline(f, line);
  chomp(line);
  {
    std::stringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, ',')) csv.header.push_back(cell);
  }
  while (std::getline(f, line)) {
    chomp(line);
    if (line.empty()) continue;
    std::vector<double> row;
    std::stringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, ',')) {
      try {
        row.push_back(std::stod(cell));
      } catch (...) {
        row.push_back(std::numeric_limits<double>::quiet_NaN());
      }
    }
    csv.rows.push_back(row);
  }
  return csv;
}

// Path of a reference file
inline std::string ref(const std::string& rel) { return std::string(THEBES_REFERENCE_DIR) + "/" + rel; }

// True if a reference file exists
inline bool has_ref(const std::string& rel) { return std::ifstream(ref(rel)).good(); }

}  // namespace testutil
