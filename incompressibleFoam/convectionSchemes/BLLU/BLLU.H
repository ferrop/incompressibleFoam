/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::BLLU

Group
    grpFvSurfaceInterpolationSchemes

Description
    BLLU: Blended linear linearUpwind scheme
    user defined blended factor
SourceFiles
    BLLU.C

\*---------------------------------------------------------------------------*/

#ifndef BLLU_H
#define BLLU_H

#include "linearUpwind.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class BLLU Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class BLLU
:
    public linearUpwind<Type>
{
    // Private Member Functions

        scalar k_; //blending factor between linear and linearUpwind

        //- No copy construct
        BLLU(const BLLU&) = delete;

        //- No copy assignment
        void operator=(const BLLU&) = delete;


public:

    //- Runtime type information
    TypeName("BLLU");


    // Constructors

        //- Construct from mesh and Istream
        BLLU
        (
            const fvMesh& mesh,
            Istream& is
        )
        :
            linearUpwind<Type>(mesh, is),
            k_(readScalar(is))
        {
            if (k_ < 0 || k_ > 1)
            {
                FatalIOErrorInFunction(is)
                    << "coefficient = " << k_
                    << " should be >= 0 and <= 1"
                    << exit(FatalIOError);
             }
        }

        //- Construct from mesh, faceFlux and Istream
        BLLU
        (
            const fvMesh& mesh,
            const surfaceScalarField& faceFlux,
            Istream& is
        )
        :
            linearUpwind<Type>(mesh, faceFlux, is),
            k_(readScalar(is))
        {
            if (k_ < 0 || k_ > 1)
            {
                FatalIOErrorInFunction(is)
                    << "coefficient = " << k_
                    << " should be >= 0 and <= 1"
                    << exit(FatalIOError);
             }
        }


    // Member Functions

        //- Return the interpolation weighting factors
        virtual tmp<surfaceScalarField> weights
        (
            const GeometricField<Type, fvPatchField, volMesh>&
        ) const
        {
            return
                (1.0 - k_)*this->mesh().surfaceInterpolation::weights()
              + k_*linearUpwind<Type>::weights();
        }

        //- Return true if this scheme uses an explicit correction
        virtual bool corrected() const
        {
            return true;
        }

        //- Return the explicit correction to the face-interpolate
        virtual tmp<GeometricField<Type, fvsPatchField, surfaceMesh>>
        correction
        (
            const GeometricField<Type, fvPatchField, volMesh>& vf
        ) const
        {
            return k_*linearUpwind<Type>::correction(vf);
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
