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

    Derived from Lagrangian::nearWallTurbulentDispersion of OpenFOAM
    (Copyright (C) 2025-2026 OpenFOAM Foundation): the eddy generation is
    unchanged; the near-wall damping of the fluctuation is added.

Class
    Foam::Lagrangian::nearWallTurbulentDispersion

Description
    Turbulent dispersion of particles by discrete eddies (the eddy interaction
    model of Lagrangian::turbulentDispersion), with the fluctuation damped near
    walls as in Matida et al. (2004).

    The isotropic eddy model gives a particle near a wall a velocity
    fluctuation of size sqrt(2k/3) in every direction, the wall-normal one
    included. In real wall turbulence the wall-normal fluctuation goes to zero
    much faster than k, so the isotropic model throws small particles onto the
    walls: it over-predicts deposition by turbulent diffusion, most with RANS
    models that keep k large next to walls (Reynolds-stress, k-epsilon).
    Matida et al. damp the fluctuation with

        f_v = 1 - exp(-C_v y+),    C_v = 0.02,

    a fit to the wall-normal fluctuation in DNS of channel flow, with
    y+ = y u_tau/nu, y the distance to the nearest wall and u_tau the friction
    velocity there. y+ is found as in the van Driest LES delta: nu/u_tau is
    carried from the wall faces into the domain with the wall distance, up to
    yPlusCutOff (f_v = 1 beyond it); u_tau comes from the effective viscosity
    and the velocity gradient at the wall, so wall functions are included.

    With "component normal" (the default) only the component of each eddy's
    fluctuation along the wall normal n = grad(y)/|grad(y)| is damped,
    u' -> u' - (1 - f_v)(u'.n)n; with "component all" the whole fluctuation is
    scaled by f_v. The eddy lifetime is not changed.

    Limits: the correction is a fit for attached boundary layers. Where u_tau
    goes to zero (separation, a stagnation point such as an airway carina) y+
    is small and the fluctuation is damped although the turbulence there is not
    wall turbulence. It does not correct the drift of particles towards low k
    that eddy models carry where k varies in space.

    Reference:
    \verbatim
        Matida, E. A., Finlay, W. H., Lange, C. F., Grgic, B. (2004).
        Improved numerical simulation of aerosol deposition in an idealized
        mouth-throat. Journal of Aerosol Science, 35(1), 1-19.
    \endverbatim

Usage
    Example specification:
    \verbatim
    <LagrangianModelName>
    {
        type        nearWallTurbulentDispersion;
        libs        ("libkabutoLagrangianModels.so");
        Cmu         0.09;   // as turbulentDispersion
        Cv          0.02;   // damping coefficient, default 0.02
        component   normal; // normal (default) or all
        yPlusCutOff 500;    // default 500; f_v = 1 beyond it
        frozen      false;  // true: y+ found once (particles on a frozen
                            // flow, solver functions); default false
    }
    \endverbatim

SourceFiles
    nearWallTurbulentDispersion.C

\*---------------------------------------------------------------------------*/

#ifndef nearWallTurbulentDispersion_H
#define nearWallTurbulentDispersion_H

#include "cloudLagrangianModel.H"
#include "drag.H"
#include "momentumTransportModel.H"
#include "restartableRandomGenerator.H"
#include "CarrierField.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace Lagrangian
{

/*---------------------------------------------------------------------------*\
                          Class nearWallTurbulentDispersion Declaration
\*---------------------------------------------------------------------------*/

class nearWallTurbulentDispersion
:
    public LagrangianModel,
    private cloudLagrangianModel
{
private:

    // Private Data

        //- Pointer to the drag model
        const drag* dragPtr_;

        //- Reference to the momentum transport model
        const momentumTransportModel& momentumTransportModel_;

        //- Model coefficient, equal to 0.09^0.75 by default
        const dimensionedScalar Cmu75_;

        //- Maximum number of individual eddies considered per step, equal to
        //  32 by default. If there are more than this then the combined effect
        //  of the eddies is represented approximately.
        const label maxDiscreteEddies_;

        //- Carrier turbulent kinetic energy
        const CarrierField<scalar>& kc_;

        //- Carrier turbulent kinetic energy dissipation rate
        const CarrierField<scalar>& epsilonc_;

        //- Damping coefficient C_v of f_v = 1 - exp(-C_v y+)
        const scalar Cv_;

        //- Damp only the wall-normal component (else the whole fluctuation)
        const bool normalOnly_;

        //- y+ beyond which f_v = 1
        const scalar yPlusCutOff_;

        //- Find the wall fields once only (frozen carrier flow)
        const bool frozen_;

        //- Damping function f_v on the carrier mesh
        mutable autoPtr<volScalarField> fvPtr_;

        //- Unit wall normal on the carrier mesh
        mutable autoPtr<volVectorField> nwPtr_;

        //- Carrier damping function
        const CarrierField<scalar>& fvc_;

        //- Carrier wall normal
        const CarrierField<vector>& nwc_;

        //- Fraction completed of the current turbulent eddy
        CloudStateField<scalar> fractionTurb_;

        //- Turbulent time-scale
        CloudStateField<scalar> tTurb_;

        //- Turbulent velocity fluctuation
        CloudStateField<vector> Uturb_;

        //- Random generator
        restartableRandomGenerator rndGen_;

        //- Average turbulent velocity fluctuation over the current sub-step
        autoPtr<LagrangianSubVectorField> avgUturbPtr_;


    // Private Member Functions

        //- Find f_v and the wall normal on the carrier mesh
        void updateWallFields() const;

        //- Damp a fluctuation at a particle
        inline vector damp
        (
            const vector& u,
            const scalar fv,
            const vector& n
        ) const
        {
            return normalOnly_ ? u - (1 - fv)*(u & n)*n : fv*u;
        }

        //- Initialise and return a reference to one of the "turb" fields
        template<class Type>
        tmp<LagrangianDynamicField<Type>> initialiseTurbField
        (
            const word& name,
            const dimensionSet& dims,
            const Type& value
        );

        //- Complete the "turb" field, adding any source conditions that are
        //  needed for injections. This has to happen after construction as it
        //  depends on the list of all models.
        template<class InjectionFieldSourceType, class Type>
        void completeTurbField(LagrangianDynamicField<Type>&);


public:

    //- Runtime type information
    TypeName("nearWallTurbulentDispersion");


    // Constructors

        //- Construct from components
        nearWallTurbulentDispersion
        (
            const word& name,
            const LagrangianMesh& mesh,
            const dictionary& modelDict,
            const dictionary& stateDict
        );


    // Member Functions

        //- Return the name of the velocity field
        virtual wordList addSupFields() const;

        //- Return true for the velocity or carrier velocity field
        virtual bool addsSupToField
        (
            const word& fieldName,
            const word& eqnFieldName
        ) const;

        //- Do post construction steps which require access to other models
        virtual void postConstruct();

        //- Hook before source evaluation
        virtual void preAddSup
        (
            const LagrangianSubScalarField& deltaT,
            const bool final
        );

        //- Add a source term to the velocity equation
        virtual void addSup
        (
            const LagrangianSubScalarField& deltaT,
            const LagrangianSubVectorSubField& U,
            LagrangianEqn<vector>& eqn
        ) const;

        //- Add a source term to the momentum equation
        virtual void addSup
        (
            const LagrangianSubScalarField& deltaT,
            const LagrangianSubScalarSubField& vOrM,
            const LagrangianSubVectorSubField& U,
            LagrangianEqn<vector>& eqn
        ) const;

        //- Hook after source evaluation
        virtual void postAddSup
        (
            const LagrangianSubScalarField& deltaT,
            const bool final
        );

        //- Write state
        virtual void writeProcessorState(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Lagrangian
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
