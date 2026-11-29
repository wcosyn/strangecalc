// SPDX-License-Identifier: GPL-2.0-or-later
#include "Util.h"
#include <cstdlib>
#include <iostream>

using std::string;


//==============================================================================================
string Util::getValue(const string& s, string property)
{
  property.append("=");
  size_t pos = s.find(property);

  if(pos == string::npos)
    return "";

  pos += property.length();

  return s.substr(pos, s.find(' ', pos) - pos);
}


//==============================================================================================
void Util::fail(const string& message)
{
  std::cerr << "ERROR: " << message << "\n";
  std::exit(1);
}


//==============================================================================================
string Util::column(int width, string s)
{
  string sep = "";
  int length = getLength(s);

  for(int i = length; i < width; i++)
    sep += " ";

  return sep + s;
}


//==============================================================================================
int Util::getLength(string s)
{
  int length = 0;
  
  for(int i = 0; i < s.length(); i++)
    {
      length++;

      if(s.at(i) == '&' && s.at(i + 1) == '#')
	i += 4;
    }

  return length;
}
