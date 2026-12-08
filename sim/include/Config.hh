#ifndef Config_h
#define Config_h 1
// Plain "key = value" settings written by make_terrain.py.
#include <map>
#include <string>

class Config {
public:
  explicit Config(const std::string& path);
  double      Get(const std::string& key) const;
  double      Get(const std::string& key, double def) const;
  std::string GetString(const std::string& key) const;
  bool        Has(const std::string& key) const { return fMap.count(key) > 0; }
  void        Set(const std::string& key, const std::string& v) { fMap[key] = v; }
  // path of a file named in the config, relative to the config's directory
  std::string Resolve(const std::string& file) const;
private:
  std::map<std::string, std::string> fMap;
  std::string fDir;
};
#endif
