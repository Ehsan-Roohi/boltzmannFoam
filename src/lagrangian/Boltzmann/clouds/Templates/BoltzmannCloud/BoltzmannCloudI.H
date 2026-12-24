/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
    Class structure after the DSMC library of OpenFOAM,
    Copyright (C) 2011-2017 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.

Description
    Inline functions of BoltzmannCloud
\*---------------------------------------------------------------------------*/

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ParcelType>
inline void Foam::BoltzmannCloud<ParcelType>::addDrift
(
    const label c,
    const real* __restrict__ d,
    const label nk
)
{
    if (drift_.empty()) return;

    scalar s = 0;
    #pragma omp simd reduction(+:s)
    for (label k = 0; k < nk; ++k) s += std::abs(d[k]);
    drift_[c] += grid_->w()*s/max(rho_[c], scales_.freeStream.rho);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ParcelType>
inline const Foam::word&
Foam::BoltzmannCloud<ParcelType>::cloudName() const
{
    return cloudName_;
}


template<class ParcelType>
inline const Foam::fvMesh&
Foam::BoltzmannCloud<ParcelType>::mesh() const
{
    return mesh_;
}


template<class ParcelType>
inline const Foam::IOdictionary&
Foam::BoltzmannCloud<ParcelType>::particleProperties() const
{
    return particleProperties_;
}


template<class ParcelType>
inline const Foam::List<Foam::word>&
Foam::BoltzmannCloud<ParcelType>::typeIdList() const
{
    return typeIdList_;
}


template<class ParcelType>
inline const typename ParcelType::constantProperties&
Foam::BoltzmannCloud<ParcelType>::constProps(label typeId) const
{
    return constProps_[typeId];
}


template<class ParcelType>
inline const Foam::VelocityGrid<typename ParcelType::real>&
Foam::BoltzmannCloud<ParcelType>::velocityGrid() const
{
    return grid_();
}


template<class ParcelType>
inline const Foam::caseScales&
Foam::BoltzmannCloud<ParcelType>::scales() const
{
    return scales_;
}


template<class ParcelType>
inline ParcelType
Foam::BoltzmannCloud<ParcelType>::parcel(const label k) const
{
    return ParcelType(grid_->c(k), grid_->w()/grid_->f0(), 0);
}


template<class ParcelType>
inline const Foam::labelList&
Foam::BoltzmannCloud<ParcelType>::inflowPatches() const
{
    return inflowPatches_;
}


template<class ParcelType>
inline typename ParcelType::real*
Foam::BoltzmannCloud<ParcelType>::boundaryF
(
    const label patchi,
    const label facei
)
{
    return fb_.data() + std::size_t(bStart_[patchi] + facei)*grid_->size();
}


template<class ParcelType>
inline const Foam::volScalarField&
Foam::BoltzmannCloud<ParcelType>::boundaryT() const
{
    return boundaryT_;
}


template<class ParcelType>
inline const Foam::volVectorField&
Foam::BoltzmannCloud<ParcelType>::boundaryU() const
{
    return boundaryU_;
}


template<class ParcelType>
inline const Foam::volScalarField&
Foam::BoltzmannCloud<ParcelType>::q() const
{
    return q_;
}


template<class ParcelType>
inline const Foam::volVectorField&
Foam::BoltzmannCloud<ParcelType>::fD() const
{
    return fD_;
}


template<class ParcelType>
inline const Foam::volScalarField&
Foam::BoltzmannCloud<ParcelType>::rhoN() const
{
    return rhoN_;
}


template<class ParcelType>
inline const Foam::volScalarField&
Foam::BoltzmannCloud<ParcelType>::rhoM() const
{
    return rhoM_;
}


template<class ParcelType>
inline const Foam::volScalarField&
Foam::BoltzmannCloud<ParcelType>::linearKE() const
{
    return linearKE_;
}


template<class ParcelType>
inline const Foam::volVectorField&
Foam::BoltzmannCloud<ParcelType>::momentum() const
{
    return momentum_;
}


template<class ParcelType>
inline const Foam::BinaryCollisionModel<Foam::BoltzmannCloud<ParcelType>>&
Foam::BoltzmannCloud<ParcelType>::binaryCollision() const
{
    return binaryCollisionModel_();
}


template<class ParcelType>
inline const Foam::WallInteractionModel<Foam::BoltzmannCloud<ParcelType>>&
Foam::BoltzmannCloud<ParcelType>::wallInteraction() const
{
    return wallInteractionModel_();
}


template<class ParcelType>
inline const Foam::WallInteractionModel<Foam::BoltzmannCloud<ParcelType>>&
Foam::BoltzmannCloud<ParcelType>::wallInteraction(const label patchi) const
{
    return
        patchWallModel_.set(patchi)
      ? patchWallModel_[patchi] : wallInteractionModel_();
}


template<class ParcelType>
inline Foam::InflowBoundaryModel<Foam::BoltzmannCloud<ParcelType>>&
Foam::BoltzmannCloud<ParcelType>::inflowBoundary()
{
    return inflowBoundaryModel_();
}


template<class ParcelType>
inline bool
Foam::BoltzmannCloud<ParcelType>::steady() const
{
    return steady_;
}


// ************************************************************************* //
