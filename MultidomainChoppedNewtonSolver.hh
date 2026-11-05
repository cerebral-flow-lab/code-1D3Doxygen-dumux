// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightInfo: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Nonlinear
 * \ingroup MultiDomain
 * \copydoc Dumux::MultiDomainChoppedNewtonSolver
 */
#ifndef DUMUX_MULTIDOMAIN_CHOPPED_NEWTON_SOLVER_HH
#define DUMUX_MULTIDOMAIN_CHOPPED_NEWTON_SOLVER_HH

#include <memory>
#include <iostream>
#include <dumux/nonlinear/newtonsolver.hh>
#include <dumux/discretization/elementsolution.hh>
#include <dumux/common/properties.hh>


namespace Dumux {
    namespace Detail {

        template<class Assembler, class Index>
        using DetectPVSwitchMultiDomain = typename Assembler::template GridVariables<Index::value>::VolumeVariables::PrimaryVariableSwitch;

    } // end namespace Detail

/*!
 * \ingroup Nonlinear
 * \ingroup MultiDomain
 * \brief Chopped Newton solver for coupled problems
 */
    template <class Assembler, class LinearSolver, class CouplingManager,
            class Reassembler = DefaultPartialReassembler,
            class Comm = Dune::Communication<Dune::MPIHelper::MPICommunicator> >
    class MultidomainChoppedNewtonSolver: public NewtonSolver<Assembler, LinearSolver, Reassembler, Comm>
    {
        using ParentType = NewtonSolver<Assembler, LinearSolver, Reassembler, Comm>;
        using typename ParentType::Backend;
        using typename ParentType::SolutionVector;
        using typename ParentType::ResidualVector;

        static constexpr bool assemblerExportsVariables = Detail::PDESolver::assemblerExportsVariables<Assembler>;

        template<std::size_t i>
        using PrimaryVariableSwitch =
                Dune::Std::detected_or_t<int, Detail::DetectPVSwitchMultiDomain, Assembler, Dune::index_constant<i>>;

        template<std::size_t i>
        using HasPriVarsSwitch =
                Dune::Std::is_detected<Detail::DetectPVSwitchMultiDomain, Assembler, Dune::index_constant<i>>; // std::true_type or std::false_type

        template<std::size_t i>
        using PrivarSwitchPtr = std::unique_ptr<PrimaryVariableSwitch<i>>;
        using PriVarSwitchPtrTuple = typename Assembler::Traits::template Tuple<PrivarSwitchPtr>;

    public:
        using typename ParentType::Variables;

        /*!
         * \brief The constructor
         */
        MultidomainChoppedNewtonSolver(std::shared_ptr<Assembler> assembler,
                                std::shared_ptr<LinearSolver> linearSolver,
                                std::shared_ptr<CouplingManager> couplingManager,
                                const Comm& comm = Dune::MPIHelper::getCommunication(),
                                const std::string& paramGroup = "")
                : ParentType(assembler, linearSolver, comm, paramGroup)
                , couplingManager_(couplingManager)
        {
            using namespace Dune::Hybrid;
            forEach(std::make_index_sequence<Assembler::Traits::numSubDomains>{}, [&](auto&& id)
            {
                const int priVarSwitchVerbosity = getParamFromGroup<int>(paramGroup, "PrimaryVariableSwitch.Verbosity", 1);
                using PVSwitch = PrimaryVariableSwitch<std::decay_t<decltype(id)>::value>;
                elementAt(priVarSwitches_, id) = std::make_unique<PVSwitch>(priVarSwitchVerbosity);
            });

            priVarsSwitchedInLastIteration_.fill(false);
        }

        /*!
         * \brief Indicates the beginning of a Newton iteration.
         */
        void newtonBeginStep(const Variables& varsCurrentIter) override
        {
            ParentType::newtonBeginStep(varsCurrentIter);
            couplingManager_->updateSolution(Backend::dofs(varsCurrentIter));
        }

        /*!
         *
         * \brief Called before the Newton method is applied to an
         *        non-linear system of equations.
         *
         * \param vars The variables representing the initial solution
         */
        void newtonBegin(Variables& vars) override
        {
            ParentType::newtonBegin(vars);

            using namespace Dune::Hybrid;
            forEach(std::make_index_sequence<Assembler::Traits::numSubDomains>{}, [&](auto&& id)
            {
                this->initPriVarSwitch_(vars, id, HasPriVarsSwitch<std::decay_t<decltype(id)>::value>{});
            });
        }
/*!
         * \brief Update the current solution of the Newton method
         *
         * \param varsCurrentIter The variables after the current Newton iteration \f$ u^{k+1} \f$
         * \param uLastIter The solution after the last Newton iteration \f$ u^k \f$
         * \param deltaU The vector of differences between the last
         *               iterative solution and the next one \f$ \Delta u^k \f$
         */
        void choppedUpdate_(Variables &varsCurrentIter,
                            const SolutionVector &uLastIter,
                            const ResidualVector &deltaU) final
        {
            auto uCurrentIter = uLastIter;
            Backend::axpy(-1.0, deltaU, uCurrentIter);
            using namespace Dune::Hybrid;
            forEach(std::make_index_sequence<Assembler::Traits::numSubDomains>{}, [&](auto&& id)
            {
                const auto& gridGeometry = this->assembler().gridGeometry(id);
                auto fvGeometry = localView(gridGeometry);
                for (const auto& element : elements(gridGeometry.gridView()))
                {
                    fvGeometry.bindElement(element);

                    for (auto&& scv : scvs(fvGeometry))
                    {
                        auto dofIdxGlobal = scv.dofIndex();
                        if constexpr(std::decay_t<decltype(id)>{} == CouplingManager::vesselDomainIdx)
                        {
                            //std::cout << dofIdxGlobal << std::endl;
                            //const auto& gridVariables = this->assembler().gridVariables(id);
                            //auto elemVolVars = localView(gridVariables.curGridVolVars());
                            //const auto volVars = elemVolVars[dofIdxGlobal];
                            //auto hematocrit = volVars.hematocrit();
                            //std::cout << " hematocrit" << hematocrit << std::endl;
                            for (int priVarIdx = 0; priVarIdx < 3; ++ priVarIdx)
                            {
                                if (priVarIdx == CouplingManager::VesselIndices::saturation)
                                    // the first index "id" is the subdomain
                                    // the second index "dofIdxGlobal" degree of freedom
                                    // the third index "priVarIdx" is the primary variable
                                    // uCurrentIter[id][dofIdxGlobal][priVarIdx] gives a scalar number:
                                    // primary variable value of dofIdxGlobal dof in domain with index id
                                    uCurrentIter[id][dofIdxGlobal][priVarIdx] = (uCurrentIter[id][dofIdxGlobal][priVarIdx] < 0.0) ? 0.0 : ((uCurrentIter[id][dofIdxGlobal][priVarIdx] > 1.0) ? 1.0 : uCurrentIter[id][dofIdxGlobal][priVarIdx]);
                                    //uCurrentIter[id][dofIdxGlobal][priVarIdx] = (uCurrentIter[id][dofIdxGlobal][priVarIdx] < 0.0) ? 0.0 : uCurrentIter[id][dofIdxGlobal][priVarIdx];
                                    //if (hematocrit < 0.1)
                                    //    uCurrentIter[id][dofIdxGlobal][priVarIdx] = 0;
                                else
                                    //uCurrentIter[id][dofIdxGlobal][priVarIdx] = (uCurrentIter[id][dofIdxGlobal][priVarIdx] < 0.0) ? 0.0 : ((uCurrentIter[id][dofIdxGlobal][priVarIdx] > 150) ? 150 : uCurrentIter[id][dofIdxGlobal][priVarIdx]);
                                    //constraint necessary to include properly the Tsoukias Flux with Lucker and Vadapalli functions
                                    uCurrentIter[id][dofIdxGlobal][priVarIdx] = (uCurrentIter[id][dofIdxGlobal][priVarIdx] < 0.0) ? 0.0 : uCurrentIter[id][dofIdxGlobal][priVarIdx];

                                // check after clipping
                                if (std::isnan(uCurrentIter[id][dofIdxGlobal][priVarIdx]) ||
                                    std::isinf(uCurrentIter[id][dofIdxGlobal][priVarIdx]))
                                    std::cout << "NaN/Inf after clipping: dof=" << dofIdxGlobal
                                              << " priVar=" << priVarIdx
                                              << " val=" << uCurrentIter[id][dofIdxGlobal][priVarIdx] << "\n";
                            }
                        }
                        else
                            uCurrentIter[id][dofIdxGlobal][0] = (uCurrentIter[id][dofIdxGlobal][0] < 0.0) ? 0.0 : uCurrentIter[id][dofIdxGlobal][0];
                    }
                }
            });
            // update the variables
            this->solutionChanged_(varsCurrentIter, uCurrentIter);

            if (this->enableResidualCriterion())
                this->computeResidualReduction_(varsCurrentIter);
        }

        /*!
         * \brief Returns true if the error of the solution is below the
         *        tolerance.
         */
        bool newtonConverged() const override
        {
            if (Dune::any_true(priVarsSwitchedInLastIteration_))
                return false;

            return ParentType::newtonConverged();
        }



        /*!
         * \brief Indicates that one Newton iteration was finished.
         *
         * \param varsCurrentIter The variables after the current Newton iteration
         * \param uLastIter The solution at the beginning of the current Newton iteration
         */
        void newtonEndStep(Variables& varsCurrentIter, const SolutionVector& uLastIter) override
        {
            using namespace Dune::Hybrid;
            forEach(std::make_index_sequence<Assembler::Traits::numSubDomains>{}, [&](auto&& id)
            {
                auto& uCurrentIter = Backend::dofs(varsCurrentIter)[id];
                if constexpr (!assemblerExportsVariables)
                    this->invokePriVarSwitch_(this->assembler().gridVariables(id),
                                              uCurrentIter, id, HasPriVarsSwitch<std::decay_t<decltype(id)>::value>{});
                else
                    this->invokePriVarSwitch_(varsCurrentIter[id], uCurrentIter, id, HasPriVarsSwitch<std::decay_t<decltype(id)>::value>{});
            });

            ParentType::newtonEndStep(varsCurrentIter, uLastIter);
            couplingManager_->updateSolution(Backend::dofs(varsCurrentIter));
        }

    protected:
        /*!
         * \brief Update solution-depended quantities like grid variables after the solution has changed.
         */
        void solutionChanged_(Variables& vars, const SolutionVector& uCurrentIter) override
        {
            couplingManager_->updateSolution(uCurrentIter);
            ParentType::solutionChanged_(vars, uCurrentIter);
        }

    private:

        /*!
         * \brief Reset the privar switch state, noop if there is no priVarSwitch
         */
        template<std::size_t i>
        void initPriVarSwitch_(Variables&, Dune::index_constant<i> id, std::false_type) {}

        /*!
         * \brief Switch primary variables if necessary
         */
        template<std::size_t i>
        void initPriVarSwitch_(Variables& vars, Dune::index_constant<i> id, std::true_type)
        {
            using namespace Dune::Hybrid;
            auto& priVarSwitch = *elementAt(priVarSwitches_, id);
            auto& sol = Backend::dofs(vars)[id];

            priVarSwitch.reset(sol.size());
            priVarsSwitchedInLastIteration_[i] = false;

            const auto& problem = this->assembler().problem(id);
            const auto& gridGeometry = this->assembler().gridGeometry(id);
            if constexpr (!assemblerExportsVariables)
                priVarSwitch.updateDirichletConstraints(problem, gridGeometry, this->assembler().gridVariables(id), sol);
            else // This expects usage of MultiDomainGridVariables
                priVarSwitch.updateDirichletConstraints(problem, gridGeometry, vars[id], sol[id]);
        }

        /*!
         * \brief Switch primary variables if necessary, noop if there is no priVarSwitch
         */
        template<class SubVars, class SubSol, std::size_t i>
        void invokePriVarSwitch_(SubVars&, SubSol&, Dune::index_constant<i> id, std::false_type) {}

        /*!
         * \brief Switch primary variables if necessary
         */
        template<class SubVars, class SubSol, std::size_t i>
        void invokePriVarSwitch_(SubVars& subVars, SubSol& uCurrentIter, Dune::index_constant<i> id, std::true_type)
        {
            // update the variable switch (returns true if the pri vars at at least one dof were switched)
            // for disabled grid variable caching
            const auto& gridGeometry = this->assembler().gridGeometry(id);
            const auto& problem = this->assembler().problem(id);

            using namespace Dune::Hybrid;
            auto& priVarSwitch = *elementAt(priVarSwitches_, id);

            // invoke the primary variable switch
            priVarsSwitchedInLastIteration_[i] = priVarSwitch.update(uCurrentIter, subVars, problem, gridGeometry);

            if (priVarsSwitchedInLastIteration_[i])
            {
                for (const auto& element : elements(gridGeometry.gridView()))
                {
                    // if the volume variables are cached globally, we need to update those where the primary variables have been switched
                    priVarSwitch.updateSwitchedVolVars(problem, element, gridGeometry, subVars, uCurrentIter);

                    // if the flux variables are cached globally, we need to update those where the primary variables have been switched
                    priVarSwitch.updateSwitchedFluxVarsCache(problem, element, gridGeometry, subVars, uCurrentIter);
                }
            }
        }

        //! the coupling manager
        std::shared_ptr<CouplingManager> couplingManager_;

        //! the class handling the primary variable switch
        PriVarSwitchPtrTuple priVarSwitches_;
        //! if we switched primary variables in the last iteration
        std::array<bool, Assembler::Traits::numSubDomains> priVarsSwitchedInLastIteration_;


    };

} // end namespace Dumux

#endif

