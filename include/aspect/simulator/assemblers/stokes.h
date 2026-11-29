// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2017-2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------

#ifndef _aspect_simulator_assemblers_stokes_h
#define _aspect_simulator_assemblers_stokes_h


#include <aspect/simulator/assemblers/interface.h>
#include <aspect/simulator_access.h>

namespace aspect
{
  namespace Assemblers
  {
    /**
     * A class containing the functions to assemble the Stokes preconditioner.
     */
    template <int dim>
    class StokesPreconditioner : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;

        void create_additional_material_model_outputs(MaterialModel::MaterialModelOutputs<dim> &outputs) const override;
    };

    /**
     * A class containing the functions to assemble the compressible adjustment
     * to the Stokes preconditioner.
     */
    template <int dim>
    class StokesCompressiblePreconditioner : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };

    /**
     * This class assembles the terms for the matrix and right-hand-side of the incompressible
     * Stokes equation for the current cell.
     */
    template <int dim>
    class StokesIncompressibleTerms : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;

        /**
         * Create AdditionalMaterialOutputsStokesRHS if we need to do so.
         */
        void create_additional_material_model_outputs(MaterialModel::MaterialModelOutputs<dim> &outputs) const override;
    };

    /**
     * This class assembles the term that arises in the viscosity term of the Stokes matrix for
     * compressible models, because the divergence of the velocity is not longer zero.
     */
    template <int dim>
    class StokesCompressibleStrainRateViscosityTerm : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };

    /**
     * This class assembles the compressibility term of the Stokes equation
     * that is caused by the compressibility in the mass conservation equation.
     * It uses an approximation that involves the reference density profile, and
     * includes this term explicitly in the right-hand side vector to preserve
     * the symmetry of the matrix.
     * This class approximates this term as
     * $- \nabla \cdot \mathbf{u} = \frac{1}{\rho^{\ast}} \frac{\partial rho}{\partial z} \frac{\mathbf{g}}{||\mathbf{g}||} \cdot \mathbf{u}$
     */
    template <int dim>
    class StokesReferenceDensityCompressibilityTerm : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };

    /**
     * This class assembles the compressibility term of the Stokes equation
     * that is caused by the compressibility in the mass conservation equation.
     * It uses an approximation that involves the reference density profile, and
     * includes this term implicitly in the matrix,
     * which is therefore not longer symmetric.
     * This class approximates this term as
     * $ - \nabla \cdot \mathbf{u} - \frac{1}{\rho^{\ast}} \frac{\partial rho{^\ast}}{\partial z} \frac{\mathbf{g}}{||\mathbf{g}||} \cdot \mathbf{u} = 0$
     */
    template <int dim>
    class StokesImplicitReferenceDensityCompressibilityTerm : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };

    /**
     * This class assembles the right-hand-side term of the Stokes equation
     * that is caused by the compressibility in the mass conservation equation.
     * This class approximates this term as
     * $ - \nabla \cdot \mathbf{u} = \kappa \rho \mathbf{g} \cdot \mathbf{u}$
     * where $\kappa$ is the compressibility provided by the material model,
     * which is frequently computed as
     * $\kappa = \frac{1}{\rho} \frac{\partial rho}{\partial p}$.
     */
    template <int dim>
    class StokesIsentropicCompressionTerm : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };

    /**
     * This class assembles the right-hand-side term of the Stokes equation
     * that is caused by the variable density in the mass conservation equation.
     * This class approximates this term as
     * $ - \nabla \cdot \mathbf{u} = \frac{1}{\rho} \frac{\partial \rho}{\partial t} + \frac{1}{\rho} \nabla \rho \cdot \mathbf{u}$
     * where the right-hand side velocity is explicitly taken from the last timestep,
     * and the density is taken from a compositional field of the type 'density'.
     */
    template <int dim>
    class StokesProjectedDensityFieldTerm : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch,
                internal::Assembly::CopyData::CopyDataBase<dim> &data) const override;
    };


    /**
     * This class assembles the right-hand-side term of the Stokes equation
     * that is caused by the compression based on the changes in (hydrostatic)
     * pressure and temperature in the mass conservation equation.
     *
     * This class approximates this term as
     * $ -\nabla \cdot \mathbf{u} = \left( \kappa \rho \textbf{g} - \alpha \nabla T \right) \cdot \textbf{u}$
     *
     * where $\frac{1}{\rho} \frac{\partial \rho}{\partial p} = \kappa$ is the compressibility,
     * $- \frac{1}{\rho}\frac{\partial \rho}{\partial T} = \alpha$ is the thermal expansion coefficient,
     * and both are defined in the material model.
     */
    template <int dim>
    class StokesHydrostaticCompressionTerm : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };

    /**
     * This class assembles the matrix and right-hand-side terms of the
     * mass conservation equation for a thermoelastic material, i.e.,
     * $\nabla \cdot \mathbf{u} = -\kappa \frac{Dp}{Dt} + \alpha \frac{DT}{Dt}$,
     * where $\kappa = \frac{1}{\rho} \frac{\partial \rho}{\partial p}$ is
     * the compressibility and
     * $\alpha = -\frac{1}{\rho}\frac{\partial \rho}{\partial T}$ is the
     * thermal expansion coefficient, both defined in the material model.
     *
     * The material derivatives are split into a local time derivative and
     * an advective part. The local time derivative of the pressure is
     * discretized with a backward Euler step and treated implicitly, which
     * adds the term $-\frac{\kappa}{\Delta t} p$ to the pressure-pressure
     * block of the Stokes system and gives the pressure an elastic memory
     * through the pressure of the previous time step. The advective part of
     * the pressure derivative is approximated as
     * $\rho \mathbf{g} \cdot \mathbf{u}$, and the temperature terms use the
     * temperature of the current linearization point and of the previous
     * time step. All terms are skipped in the first time step, where no time
     * step size is defined yet.
     */
    template <int dim>
    class StokesThermoelasticCompressionTerm : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };

    /**
     * This class assembles the contribution of the thermoelastic
     * pressure-pressure term $\frac{\kappa}{\Delta t} p$ to the
     * approximation of the Schur complement in the Stokes preconditioner.
     */
    template <int dim>
    class StokesThermoelasticPreconditioner : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };

    /**
     * This class assembles the right-hand-side terms that are used to weakly
     * prescribe the boundary tractions.
     */
    template <int dim>
    class StokesBoundaryTraction : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };

    /**
     * This class computes the local pressure shape function integrals that
     * are later used to make the Stokes equations compatible to its right hand
     * side. For more information why this is necessary see Section 3.2.2 of
     * Heister et al. (2017), "High Accuracy Mantle Convection Simulation
     * through Modern Numerical Methods. II: Realistic Models and Problems."
     */
    template <int dim>
    class StokesPressureRHSCompatibilityModification : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };

    /**
     * This class adds source term to the right hand side of the
     * continuity equation. The prescribed quantity is taken from
     * PrescribedDilation plugin.
     */
    template <int dim>
    class StokesPrescribedDilation : public Assemblers::Interface<dim>,
      public SimulatorAccess<dim>
    {
      public:
        void
        execute(internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const override;
    };
  }
}


#endif
