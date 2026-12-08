#include "Config.hh"
#include "G4Exception.hh"
#include <fstream>
#include <sstream>

static std::string trim(const std::string& s) {
  auto b = s.find_first_not_of(" \t\r\n");
  if (b == std::string::npos) return "";
  auto e = s.find_last_not_of(" \t\r\n");
  return s.substr(b, e - b + 1);
}

Config::Config(const std::string& path) {
  std::ifstream in(path);
  if (!in) G4Exception("Config", "cfg001", FatalException,
                       ("cannot open config " + path).c_str());
  auto slash = path.find_last_of('/');
  fDir = (slash == std::string::npos) ? "." : path.substr(0, slash);
  std::string line;
  while (std::getline(in, line)) {
    auto h = line.find('#');
    if (h != std::string::npos) line = line.substr(0, h);
    auto eq = line.find('=');
    if (eq == std::string::npos) continue;
    fMap[trim(line.substr(0, eq))] = trim(line.substr(eq + 1));
  }
}

double Config::Get(const std::string& key) const {
  auto it = fMap.find(key);
  if (it == fMap.end())
    G4Exception("Config", "cfg002", FatalException,
                ("missing config key " + key).c_str());
  return std::stod(it->second);
}

double Config::Get(const std::string& key, double def) const {
  auto it = fMap.find(key);
  return it == fMap.end() ? def : std::stod(it->second);
}

std::string Config::GetString(const std::string& key) const {
  auto it = fMap.find(key);
  if (it == fMap.end())
    G4Exception("Config", "cfg002", FatalException,
                ("missing config key " + key).c_str());
  return it->second;
}

std::string Config::Resolve(const std::string& file) const {
  if (!file.empty() && file[0] == '/') return file;
  return fDir + "/" + file;
}
