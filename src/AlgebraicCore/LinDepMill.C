//   Copyright (c)  2018,2026  John Abbott,  Anna M. Bigatti

//   This file is part of the source of CoCoALib, the CoCoA Library.
//
//   CoCoALib is free software: you can redistribute it and/or modify
//   it under the terms of the GNU General Public License as published by
//   the Free Software Foundation, either version 3 of the License, or
//   (at your option) any later version.
//
//   CoCoALib is distributed in the hope that it will be useful,
//   but WITHOUT ANY WARRANTY; without even the implied warranty of
//   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//   GNU General Public License for more details.
//
//   You should have received a copy of the GNU General Public License
//   along with CoCoALib.  If not, see <http://www.gnu.org/licenses/>.


#include "CoCoA/LinDepMill.H"
#include "CoCoA/error.H"
#include "CoCoA/MatrixFp.H"
#include "CoCoA/ring.H"
#include "CoCoA/RingFp.H"
#include "CoCoA/SmallFpImpl.H"
#include "CoCoA/utils.H"
#include "CoCoA/VectorOps.H"

//#include <vector>
using std::vector;
#include <limits>
using std::numeric_limits;

namespace CoCoA
{

  LinDepMill::~LinDepMill() {}


  class LinDepMillBase
  {
  public:
    LinDepMillBase(const ring& k, long n);
    virtual bool myAppendVec(const std::vector<RingElem>& v) = 0;
    virtual const std::vector<RingElem>& myLinReln() const = 0;
    virtual ~LinDepMillBase();
  protected:
    void myCheckVec(const std::vector<RingElem>& v) const /*final*/;
  protected: // data members
    /*const*/ ring myRing;
    /*const*/ int myDim;

  };

  LinDepMillBase::LinDepMillBase(const ring& k, long dim):
      myRing(k),
      myDim(dim)  // static_cast ???
  {
    if (!IsField(k))  CoCoA_THROW_ERROR1(ERR::ReqField);
    if (dim <= 0)  CoCoA_THROW_ERROR2(ERR::ReqPositive, "dimension");
    if (dim > numeric_limits<int>::max())  CoCoA_THROW_ERROR2(ERR::ArgTooBig, "dimension");
  }

  void LinDepMillBase::myCheckVec(const std::vector<RingElem>& v) const
  {
    if (len(v) != myDim)  CoCoA_THROW_ERROR1(ERR::IncompatDims);
    if (owner(v[0]) != myRing || !HasUniqueOwner(v))
      CoCoA_THROW_ERROR1(ERR::MixedRings);
  }


  bool LinDepMill::myAppendVec(const std::vector<RingElem>& v)
  { return myImpl->myAppendVec(v); }

  const std::vector<RingElem>& LinDepMill::myLinReln() const
  { return myImpl->myLinReln(); }

  LinDepMillBase::~LinDepMillBase() {}


  //----- LinDepMill_generic --------------------------------------

  class LinDepMill_generic: public LinDepMillBase
  {
  public:
    // ctor is private (see below)
    bool myAppendVec(const std::vector<RingElem>& v) override final;
    const std::vector<RingElem>& myLinReln() const override final { return myLinRelnValue; }
// DEFAULT DTOR is OK    virtual ~LinDepMill_generic();
  
  private: // ctor
    LinDepMill_generic(const ring& k, long dim); // called only by LinDepMill ctor
    friend LinDepMill;

  private:
    std::vector< std::vector<RingElem> > myM;
    std::vector< std::vector<RingElem> > myRowRepr;
    std::vector<int> myColIndices;
    std::vector<RingElem> myLinRelnValue;
  };


  LinDepMill_generic::LinDepMill_generic(const ring& K, long dim):
      LinDepMillBase(K,dim) // checks the args
  {
    myM.reserve(dim);
    myRowRepr.reserve(dim);
    myColIndices.reserve(dim);
    myLinRelnValue.reserve(dim);
  }

  
  // rtn value is true iff vec reduced to zero (i.e. was in the span of earlier vecs)
  // If reduces to zero then a linear dependency is kept in myLinRelnValue
  bool LinDepMill_generic::myAppendVec(const std::vector<RingElem>& vec)
  {
    myCheckVec(vec);
    vector<RingElem> v(vec);
    const long ncols = len(myM);
    for (RingElem& entry: myLinRelnValue)  { entry = 0; }
    myLinRelnValue.resize(ncols, zero(myRing));
    myLinRelnValue.push_back(one(myRing));
    for (long i=0; i < ncols; ++i)
    {
      const long col = myColIndices[i];
      if (IsZero(v[col]))  continue;
      const RingElem c = v[col]/myM[i][col];
      for (long j=0; j < myDim; ++j)
        v[j] -= c*myM[i][j];
      for (long j=0; j < len(myRowRepr[i]); ++j)
        myLinRelnValue[j] -= c*myRowRepr[i][j];
    }
    bool IsLinDep = true;
    for (long i=0; i < myDim; ++i)
    {
      if (IsZero(v[i]))  continue;
      // if v!=0 adjoin it to the mill:
      IsLinDep = false;
      myM.push_back(v);
      myColIndices.push_back(i);
      myRowRepr.push_back(myLinRelnValue);
      break;
    }
    return IsLinDep;
  }


  //----- LinDepMill_Fp --------------------------------------

  class LinDepMill_Fp: public LinDepMillBase
  {
  public:
    // ctor is private (see below)
    bool myAppendVec(const std::vector<RingElem>& v) override final;
    const std::vector<RingElem>& myLinReln() const override final  { return myLinRelnValue; }
// DEFAULT DTOR is OK    virtual ~LinDepMill_Fp();
  
  private: // private ctor
    LinDepMill_Fp(const ring& k, long dim); // called only by LinDepMill ctor
    friend class LinDepMill;
  private:
    // std::vector< std::vector<RingElem> > myM;
    // std::vector< std::vector<RingElem> > myRowRepr;
    // std::vector<int> myColIndices;
    std::vector<RingElem> myLinRelnValue;
    SmallFpImpl myArithModP;
    LinDepFp myMill;
  };

  LinDepMill_Fp::LinDepMill_Fp(const ring& k, long dim):
      LinDepMillBase(k, dim),
      myLinRelnValue(),
      myArithModP(ConvertTo<long>(characteristic(k))),
      myMill(myArithModP,dim)
  {
    // Args already checked by caller LinDepMill::LinDepMill (see below)
  }


  bool LinDepMill_Fp::myAppendVec(const std::vector<RingElem>& v)
  {
    myCheckVec(v);
    vector<SmallFpImpl::value> vec(myDim);
    for (int i=0; i < myDim; ++i)
      vec[i] = myArithModP.myReduce(ConvertTo<BigInt>(v[i]));
    const bool IsLinDep = myMill.myAppendVec(vec);
    if (IsLinDep)
    {
      const vector<SmallFpImpl::value>& reln = myMill.myLinReln();
      myLinRelnValue.resize(len(reln), zero(myRing));
      for (int i=0; i < len(reln); ++i)
        myLinRelnValue[i] = myArithModP.myExportNonNeg(reln[i]);
    }
    return IsLinDep;
  }


  LinDepMill::LinDepMill(const ring& k, long dim)
  {
    // Base class LinDepMillBase will check args for sanity
    if (IsRingFp(k))
      myImpl.reset(new LinDepMill_Fp(k, dim));
    else
      myImpl.reset(new LinDepMill_generic(k, dim));
  }



} // end of namespace CoCoA
