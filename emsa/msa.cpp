#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <iterator>
#include <map>
#include <numeric>
#include <limits>
#include <stdexcept>
#include "molecule_simple.hh"
#include "polynomial.hh"
#include "monomial.hh"

using namespace std;
using namespace molecule;
using namespace MONO;
using namespace POLY;

int main(int argc, char **argv){
  
  if (argc < 3 ) {
    cerr << "please specify the molecule type!"<< endl;
    cerr << "symtax: "<< endl;
    cerr << "./msa [max degree] [molecule configuration] "<< endl;
    return 1;
  }
  
  
  // the first arguments: the maximum degree
  auto number = [](const char* text) -> size_t {
    std::string value(text);
    if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
      throw std::invalid_argument("arguments must be nonnegative integers");
    const unsigned long long parsed = std::stoull(value);
    if (parsed > std::numeric_limits<size_t>::max()) throw std::out_of_range("argument too large");
    return static_cast<size_t>(parsed);
  };
  try {
  size_t mxd = number(argv[1]); 
  
  // check the molecule
  
  // read in the molecule configuration
  size_t ng = argc - 2;
  vector<size_t> mol(ng);
  size_t natom = 0;
  ostringstream strBuff;
  strBuff << "MOL_";
  for(size_t i=0; i < ng;i++) {
    mol[i] = number(argv[i+2]);
    if (mol[i] == 0 || mol[i] > std::numeric_limits<size_t>::max() - natom)
      throw std::invalid_argument("atom counts must be positive and their sum representable");
    natom += mol[i];
    strBuff << mol[i] << "_";
  }
  strBuff << mxd;
  
  if (natom < 2 || natom > std::numeric_limits<size_t>::max() / (natom - 1))
    throw std::invalid_argument("need at least two atoms and a representable pair count");
  size_t nbond = natom * (natom - 1)/2;
  
  // print out the molecule configuration
  // cout << "MOLECULE:";
  // copy(mol,mol+ng, ostream_iterator<int>(cout, " ")); 
  // cout << endl;
  
  monomial mono(nbond, mxd);
  monomial pm;			// permuted monomial
  
  set<monomial,  monocmp> bseed; // basis seed, seed for each mono oribit
  set<monomial,  monocmp> orbit; // orbit of a monomial
  set<polynomial,polycmp> basis;
  
  // Adjacent transpositions generate each species' full symmetric group.
  // Close each orbit under these generators, visiting every distinct term
  // once rather than applying every group element to every seed candidate.
  vector<vector<size_t> > generators;
  size_t offset = 0;
  for (size_t group=0; group<ng; ++group) {
    for (size_t atom=offset; atom+1<offset+mol[group]; ++atom) {
      vector<size_t> perm(natom);
      std::iota(perm.begin(), perm.end(), size_t(0));
      std::swap(perm[atom], perm[atom+1]);
      generators.push_back(mole_bond(perm));
    }
    offset += mol[group];
  }
  orbit_index lookup;
  do {
    if (lookup.find(mono) != lookup.end()) continue;
    orbit.clear();
    orbit.insert(mono);
    lookup.emplace(mono, 0);
    vector<monomial> pending(1, mono);
    for (size_t next=0; next<pending.size(); ++next) {
      monomial current = pending[next];
      for (const auto& generator : generators) {
        pm = current;
        pm.permute(generator);
        if (lookup.emplace(pm, 0).second) {
          orbit.insert(pm);
          pending.push_back(pm);
        }
      }
    }
    bseed.insert(*orbit.begin());
    basis.insert(polynomial(orbit));
  } while (mono++);

  // copy the invariant basis into a vector
  vector<polynomial> vbasis(basis.size());
  set<polynomial, polycmp>::iterator spit;
  size_t i=0;
  for(spit=basis.begin();spit!=basis.end();spit++){
    vbasis[i] = *spit;
    vbasis[i].id(i);
    for (const auto& term : vbasis[i].monos()) lookup.at(term) = i;
    i++;
  }
  
  // clear the basis in the set structure
  basis.clear();
  
  // ========================================================================
  // now we want to loop over all the polynomials, and find out all those
  // single term polynomials that cannot be factorized.
  
  vector<polynomial>::iterator vpit;
  vector<monomial> prime;
  vector<monomial>::iterator vmit;
  vpit = vbasis.begin(); 
  if(vpit->seed().is_zero()) vpit++;	// skip the first poly if it is zero;
  
  for(;vpit!=vbasis.end();vpit++){
    if(vpit->size()==1){		// single term poly
      monomial seed;
      seed = vpit->seed();
      if(seed.is_prime(prime))	
	prime.push_back(seed);
    }
  }
  
  // ========================================
  // show the prime polynomials
  // ========================================
  /*
  for(vmit=prime.begin();vmit!=prime.end();vmit++) 
  cout << *vmit << endl;
  cout << "--" << endl;
  */
  // ========================================
  // save the entire originial invariant basis
  // ========================================
  string file_bas = strBuff.str() + ".BAS";
  ofstream fbas;
  fbas.open(file_bas.c_str());
  if (!fbas) throw std::runtime_error("cannot open output file");
  for(vpit=vbasis.begin();vpit!=vbasis.end();vpit++) fbas << *vpit;
  fbas.clear();
  fbas.close();
  
  // factor a high order term into a product and some minus
  string file_foc=strBuff.str() + ".FOC";
  string file_map=strBuff.str() + ".MAP";
  ofstream ffoc, fmap;
  ffoc.open(file_foc.c_str());
  if (!ffoc) throw std::runtime_error("cannot open output file");
  fmap.open(file_map.c_str());
  if (!fmap) throw std::runtime_error("cannot open output file");
  
  // this is the vector to save the information for every basis, the first
  // element is used to save the basis character:
  // ====================
  // 0: prime  mono
  // 1: second mono
  // 2: prime  poly
  // 3: second poly
  // ========================================
  
  vector< vector<size_t> > fbasis; 
  vector<size_t> cur_basis,tmpv;
  vector<monomial> foc_amonos, monos;
  polynomial pa,pb,ph;
  vpit=vbasis.begin();
  //ffoc << "@"  << setw(3) << vpit->degree() << "|" << *vpit;
  ffoc << *vpit;
  monos = vpit->monos();
  foc_amonos.insert(foc_amonos.end(),monos.begin(),monos.end());
  
  // put the mono into the fbasis;
  cur_basis.push_back(2);	// character, prime mono
  cur_basis.push_back(0);	// 
  fbasis.push_back(cur_basis);
  cur_basis.clear();
  
  vpit++;
  
  for(;vpit!=vbasis.end();vpit++){ // loop over the basis set
    ph = *vpit;
    if(is_in(ph.seed(), prime)) {
      //ffoc << "@" << setw(3) << ph.degree() << "|" << ph;
      ffoc << ph;
      monos = ph.monos();
      // there are supposed to be prime_poly with charater 2, and we
      // save the mono ids
      cur_basis.push_back(2);
      for(size_t i=0;i<monos.size();i++)
	cur_basis.push_back(foc_amonos.size()+i);
      fbasis.push_back(cur_basis);
      cur_basis.clear();
      foc_amonos.insert(foc_amonos.end(),monos.begin(),monos.end());
    }
    else{
      vector<size_t> dd = ph.decomp(bseed, vbasis, prime, lookup);
      
      if(check_order(dd)){
	// fmap << " " << setw(3) << vpit->degree() << "|";
	// fmap << setw(4) << dd[0] << "|";
	// fmap << setw(4) << dd[0] << setw(4);
	for(size_t i=0;i<dd.size();i++) fmap << setw(4) << dd[i] << " ";
	fmap << endl;
	vector<size_t>::iterator it;
	it = dd.begin();
	it++;
	cur_basis.push_back(3);
	cur_basis.insert(cur_basis.end(),it,dd.end());
	fbasis.push_back(cur_basis);
	cur_basis.clear();
      }
      else {
	// ffoc << "#" << setw(3) << vpit->degree() << "|" << endl;
	ffoc << ph;
	monos = ph.monos();
	cur_basis.push_back(2);
	for(size_t i=0;i<monos.size();i++)
	  cur_basis.push_back(foc_amonos.size()+i);
	fbasis.push_back(cur_basis);
	cur_basis.clear();
	foc_amonos.insert(foc_amonos.end(),monos.begin(),monos.end());
      }
    }  
  }
  ffoc.close(); 
  fmap.close(); 
  
  // for(vmit=foc_amonos.begin();vmit !=foc_amonos.end();vmit++)
  //   cout << *vmit << endl;
  vector< vector<size_t> > mono_comp;
  // we need to save the composition of every mono with a status indicator
  // 0: prime mono
  // 1: second mono
  
  vmit=foc_amonos.begin();
  
  cur_basis.push_back(0);	// prime mono
  tmpv = vmit->out();		// the decomposition
  cur_basis.insert(cur_basis.end(),tmpv.begin(),tmpv.end());
  mono_comp.push_back(cur_basis);
  cur_basis.clear();
  vmit++;
  std::map<monomial, size_t, monocmp> earlier;
  for(;vmit!=foc_amonos.end();vmit++){
    // cout << setw(3) << vmit - foc_amonos.begin() << '|'
    // 	 << *vmit << " : ";
    vector<monomial>::iterator it;
    it=foc_amonos.begin();
    it++;
    for(;it!=vmit;it++){
      if(vmit->has_factor(*it)) {
	size_t ida;
	ida = it-foc_amonos.begin();
	monomial mb;
	vmit->pdecomp(*it, mb);
        const auto quotient = earlier.find(mb);
        if (quotient == earlier.end()) continue;
        size_t idb = quotient->second;
	// second mono
	cur_basis.push_back(1);	  // second mono
	cur_basis.push_back(ida); // second mono decomp
	cur_basis.push_back(idb); // second mono decomp
	mono_comp.push_back(cur_basis);
	cur_basis.clear();
	
	// cout << *it << "(" << ida << ")" << "+ " 
	//      << mb  << "(" << idb << ")"
	//      << endl;
	
	break;
      }
    }
    if(it==vmit) {
      // vmit is a prime mono
      cur_basis.push_back(0);	// prime mono
      tmpv = vmit->out();	// the decomposition
      cur_basis.insert(cur_basis.end(),tmpv.begin(),tmpv.end());
      mono_comp.push_back(cur_basis);
      cur_basis.clear();
      // cout << endl;
    }
    earlier.emplace(*vmit, static_cast<size_t>(vmit-foc_amonos.begin()));
  }
  vector< vector<size_t> >::iterator vvit;
  // show the mono_set configuration
  string file_mono = strBuff.str() + ".MONO";
  ofstream fmono;
  fmono.open(file_mono.c_str());
  if (!fmono) throw std::runtime_error("cannot open output file");
  for(vvit = mono_comp.begin();vvit!=mono_comp.end();vvit++){
    copy(vvit->begin(), vvit->end(), ostream_iterator<size_t>(fmono, " ")); 
    fmono << endl;
  }
  fmono.close();
  
  // show the fbasis configuration
  string file_poly = strBuff.str() + ".POLY";
  ofstream fpoly;
  fpoly.open(file_poly.c_str());
  if (!fpoly) throw std::runtime_error("cannot open output file");
  for(vvit = fbasis.begin();vvit!=fbasis.end();vvit++){
    copy(vvit->begin(), vvit->end(), ostream_iterator<size_t>(fpoly, " ")); 
    fpoly << endl;
  }
  fpoly.close();

  return 0;
  } catch (const std::exception& error) {
    std::cerr << "msa: " << error.what() << std::endl;
    return 1;
  }
}

