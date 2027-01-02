/*---------------------------------------------------------------------------*\
  Kabuto CFD modules for OpenFOAM-14
  Copyright (C) 2026 Kabuto CFD
-------------------------------------------------------------------------------
License
    This file is part of kabuto-foam-modules, add-on libraries for OpenFOAM.

    It is free software: you can redistribute it and/or modify it under the
    terms of the GNU General Public License as published by the Free Software
    Foundation, either version 3 of the License, or (at your option) any later
    version.

    It is distributed in the hope that it will be useful, but WITHOUT ANY
    WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
    FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
    details.

    You should have received a copy of the GNU General Public License along
    with it.  If not, see <http://www.gnu.org/licenses/>.

    The structure follows CoBlended of OpenFOAM
    (Copyright (C) 2015-2026 OpenFOAM Foundation).

Class
    Foam::wallLayerBlended

Description
    Two interpolation schemes blended by the distance from the walls in cell
    layers: scheme 1 on the faces between cells of the first nLayers cell
    layers from the wall patches, scheme 2 everywhere else.

        phi_f = b phi_f,1 + (1 - b) phi_f,2,
        b = 1 when both cells of the face are in layers 1..nLayers, else 0

    Layer 1 is the cells with a face on a wall patch; layer k + 1 the cells
    sharing a face with layer k (across processor boundaries too), so in
    prismatic wall layers it is the prism layer number.

    Made for wall-modelled LES on meshes that need an upwind-biased scheme in
    the bulk (e.g. LUST on polyhedral meshes): the upwind part damps the
    resolved eddies in the first cells and adds a step to the mean velocity
    between the first and second cell (the log-layer mismatch). Central
    differencing (linear) in the wall layers only removes it while the bulk
    keeps the stabilising scheme. In a channel at Re_tau 2000, linear in two
    wall layers and LUST above gave the same profile and wall stress as linear
    everywhere.

    Optional guards, which return parts of the wall layers to scheme 2:
    - maxNonOrtho <deg>: cells whose largest face non-orthogonality exceeds
      it;
    - featureAngle <deg>: the cells within nLayers face neighbours of a wall
      feature edge, i.e. an edge where two wall faces meet at more than
      featureAngle, two wall patches meet (at any angle, also tangentially)
      or a wall meets an inlet / outlet (a duct entry, a sharp lip, a corner
      between walls). Central differencing next to such edges blew up a
      swirling LES on a polyhedral mesh within 50-70 steps, while it was
      stable on the smooth walls; at the tangential junction of an inlet duct
      with the body it kept a large step-to-step oscillation of the velocity
      that LUST damps.

    The blending factor is computed once and kept in the mesh registry; not
    for meshes whose topology changes during the run.

Usage
    \verbatim
    divSchemes
    {
        div(phi,U)  Gauss wallLayerBlended <nLayers> [maxNonOrtho <deg>]
                        [featureAngle <deg>] <scheme 1> <scheme 2>;
    }
    \endverbatim

    Example: linear in the first two wall layers, LUST elsewhere:
    \verbatim
    div(phi,U)  Gauss wallLayerBlended 2 linear LUST grad(U);
    \endverbatim
    and with both guards:
    \verbatim
    div(phi,U)  Gauss wallLayerBlended 2 maxNonOrtho 40 featureAngle 30
                    linear LUST grad(U);
    \endverbatim
    Load the library in system/controlDict:
    \verbatim
    libs ("libkabutoInterpolationSchemes.so");
    \endverbatim

SourceFiles
    wallLayerBlended.C
    wallLayerBlendingFactor.C

\*---------------------------------------------------------------------------*/

#ifndef wallLayerBlended_H
#define wallLayerBlended_H

#include "surfaceInterpolationScheme.H"
#include "blendedSchemeBase.H"
#include "wallLayerBlendingFactor.H"
#include "Pair.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class wallLayerBlended Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class wallLayerBlended
:
    public surfaceInterpolationScheme<Type>,
    public blendedSchemeBase<Type>
{
    // Private Data

        //- Number of wall cell layers that take scheme 1
        const label nLayers_;

        //- Guards (degrees, <= 0: off): maxNonOrtho, featureAngle
        const Pair<scalar> guards_;

        //- Scheme 1 (wall layers)
        tmp<surfaceInterpolationScheme<Type>> tScheme1_;

        //- Scheme 2 (elsewhere)
        tmp<surfaceInterpolationScheme<Type>> tScheme2_;


    // Private Member Functions

        //- Read the optional "maxNonOrtho <deg>" and "featureAngle <deg>"
        //  after nLayers, in any order
        Pair<scalar> readGuards(Istream& is) const
        {
            if (nLayers_ < 1)
            {
                FatalIOErrorInFunction(is)
                    << "nLayers = " << nLayers_ << " should be >= 1"
                    << exit(FatalIOError);
            }

            Pair<scalar> g(0, 0);
            while (true)
            {
                token t(is);
                if
                (
                    t.isWord()
                 && (
                        t.wordToken() == "maxNonOrtho"
                     || t.wordToken() == "featureAngle"
                    )
                )
                {
                    const scalar a = readScalar(is);
                    if (a <= 0 || a >= 180)
                    {
                        FatalIOErrorInFunction(is)
                            << t.wordToken() << " = " << a
                            << " should be in (0, 180) degrees"
                            << exit(FatalIOError);
                    }
                    if (t.wordToken() == "maxNonOrtho")
                    {
                        g.first() = a;
                    }
                    else
                    {
                        g.second() = a;
                    }
                }
                else
                {
                    is.putBack(t);
                    return g;
                }
            }
        }

        //- The blending factor of this setting
        const surfaceScalarField& factor() const
        {
            return wallLayerBlendingFactor
            (
                this->mesh(),
                nLayers_,
                guards_.first(),
                guards_.second()
            );
        }


public:

    //- Runtime type information
    TypeName("wallLayerBlended");


    // Constructors

        //- Construct from mesh and Istream
        wallLayerBlended(const fvMesh& mesh, Istream& is)
        :
            surfaceInterpolationScheme<Type>(mesh),
            nLayers_(readLabel(is)),
            guards_(readGuards(is)),
            tScheme1_(surfaceInterpolationScheme<Type>::New(mesh, is)),
            tScheme2_(surfaceInterpolationScheme<Type>::New(mesh, is))
        {}

        //- Construct from mesh, faceFlux and Istream
        wallLayerBlended
        (
            const fvMesh& mesh,
            const surfaceScalarField& faceFlux,
            Istream& is
        )
        :
            surfaceInterpolationScheme<Type>(mesh),
            nLayers_(readLabel(is)),
            guards_(readGuards(is)),
            tScheme1_
            (
                surfaceInterpolationScheme<Type>::New(mesh, faceFlux, is)
            ),
            tScheme2_
            (
                surfaceInterpolationScheme<Type>::New(mesh, faceFlux, is)
            )
        {}

        //- Disallow default bitwise copy construction
        wallLayerBlended(const wallLayerBlended&) = delete;


    // Member Functions

        //- Return the face-based blending factor (1 = scheme 1)
        virtual tmp<surfaceScalarField> blendingFactor
        (
            const VolField<Type>& vf
        ) const
        {
            return surfaceScalarField::New
            (
                vf.name() + "BlendingFactor",
                factor()
            );
        }

        //- Return the interpolation weighting factors
        tmp<surfaceScalarField> weights(const VolField<Type>& vf) const
        {
            const surfaceScalarField& bf = factor();

            return
                bf*tScheme1_().weights(vf)
              + (scalar(1) - bf)*tScheme2_().weights(vf);
        }

        //- Return the face-interpolate of the given cell field
        //  with explicit correction
        tmp<SurfaceField<Type>> interpolate(const VolField<Type>& vf) const
        {
            const surfaceScalarField& bf = factor();

            return
                bf*tScheme1_().interpolate(vf)
              + (scalar(1) - bf)*tScheme2_().interpolate(vf);
        }

        //- Return true if this scheme uses an explicit correction
        virtual bool corrected() const
        {
            return tScheme1_().corrected() || tScheme2_().corrected();
        }

        //- Return the explicit correction to the face-interpolate
        virtual tmp<SurfaceField<Type>> correction
        (
            const VolField<Type>& vf
        ) const
        {
            const surfaceScalarField& bf = factor();

            if (tScheme1_().corrected())
            {
                if (tScheme2_().corrected())
                {
                    return
                        bf*tScheme1_().correction(vf)
                      + (scalar(1) - bf)*tScheme2_().correction(vf);
                }
                else
                {
                    return bf*tScheme1_().correction(vf);
                }
            }
            else if (tScheme2_().corrected())
            {
                return (scalar(1) - bf)*tScheme2_().correction(vf);
            }
            else
            {
                return tmp<SurfaceField<Type>>(nullptr);
            }
        }


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const wallLayerBlended&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
