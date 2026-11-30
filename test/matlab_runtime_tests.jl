# These tests exercise the actual ODE solving functionality, which requires a
# usable MATLAB engine. They are gated on the engine being startable: on CI
# runners (and any machine without a licensed/working MATLAB) starting an
# MSession is impossible, so the engine-dependent smoke tests are skipped with a
# notice rather than failing. Where a working MATLAB engine is present the full
# solve path runs and must succeed.
using MATLAB, MATLABDiffEq, ParameterizedFunctions, SciMLBase, Test

# `libmx_size == 0` means MATLAB.jl was built without a MATLAB installation
# (the build-time CI fallback), so the engine libraries were never loaded.
# Even when libraries are present, starting an MSession can still fail (no
# license, no display), so probe an actual session before running the solves.
function matlab_engine_available()
    MATLAB.libmx_size > 0 || return false
    return try
        MATLAB.get_default_msession()
        true
    catch
        false
    end
end

struct MATLABSessionWithoutStats
    session::MATLAB.MSession
end

MATLAB.put_variable(bridge::MATLABSessionWithoutStats, name::Symbol, value) =
    MATLAB.put_variable(bridge.session, name, value)
MATLAB.get_mvariable(bridge::MATLABSessionWithoutStats, name::Symbol) =
    MATLAB.get_mvariable(bridge.session, name)

function MATLAB.eval_string(bridge::MATLABSessionWithoutStats, command::String)
    if command == "mxsol = ode45(diffeqf,tspan,u0,options);"
        command *= " if isfield(mxsol,'stats'), mxsol = rmfield(mxsol,'stats'); end"
    end
    return MATLAB.eval_string(bridge.session, command)
end

@testset "MATLAB runtime solve" begin
    if !matlab_engine_available()
        if get(ENV, "MATLABDIFFEQ_REQUIRE_ENGINE", "false") == "true"
            error("MATLABDIFFEQ_REQUIRE_ENGINE=true but no usable MATLAB engine is available.")
        end
        @info "MATLAB engine not available on this machine; skipping engine-dependent solve tests."
    else
        @testset "ode45 statistics in one MATLAB session" begin
            f = SciMLBase.ODEFunction{false, SciMLBase.FullSpecialize}(
                (u, p, t) -> -p[1] .* u
            )
            prob = SciMLBase.ODEProblem(f, [1.0], (0.0, 1.0), [1.0])
            tolerances = (reltol = 1.0e-9, abstol = 1.0e-11)
            session = MATLAB.get_default_msession()

            sol = SciMLBase.solve(prob, MATLABDiffEq.ode45(); tolerances...)
            @test sol isa SciMLBase.ODESolution
            # The struct output stores the solver's chosen points in mxsol.x.
            @test length(sol.t) > 2
            @test (first(sol.t), last(sol.t)) == prob.tspan
            @test all(>(0), diff(sol.t))
            @test all(isapprox.(only.(sol.u), exp.(-sol.t); rtol = 1.0e-7, atol = 1.0e-9))

            MATLAB.eval_string(session, "matlabdiffeq_test_has_stats = double(isfield(mxsol,'stats'));")
            first_ode45_result_has_stats = MATLAB.get_variable(:matlabdiffeq_test_has_stats) == 1.0
            @test first_ode45_result_has_stats
            if first_ode45_result_has_stats
                MATLAB.eval_string(
                    session,
                    "matlabdiffeq_test_counters = [mxsol.stats.nfevals, mxsol.stats.nsteps, mxsol.stats.nfailed];"
                )
                nfevals, nsteps, nfailed = MATLAB.get_variable(:matlabdiffeq_test_counters)
                @test sol.stats isa SciMLBase.DEStats
                @test sol.stats.nf == nfevals > 0
                @test sol.stats.naccept == nsteps > 0
                @test sol.stats.nreject == nfailed >= 0
            end

            # Strip the stats field from a second real result before the bridge reads it.
            get_session = () -> MATLABSessionWithoutStats(session)
            no_stats = SciMLBase.solve(
                prob, MATLABDiffEq.ode45(), nothing, nothing, nothing, get_session;
                tolerances...
            )
            @test no_stats isa SciMLBase.ODESolution
            @test no_stats.t == sol.t
            @test all(isapprox.(only.(no_stats.u), exp.(-no_stats.t); rtol = 1.0e-7, atol = 1.0e-9))
            @test no_stats.stats === nothing
        end

        f = @ode_def_bare LotkaVolterra begin
            dx = a * x - b * x * y
            dy = -c * y + d * x * y
        end a b c d
        p = [1.5, 1, 3, 1]
        tspan = (0.0, 10.0)
        u0 = [1.0, 1.0]
        prob = SciMLBase.ODEProblem(f, u0, tspan, p)
        sol = SciMLBase.solve(prob, MATLABDiffEq.ode45())
        @test length(sol.t) > 0

        function lorenz(du, u, p, t)
            du[1] = 10.0(u[2] - u[1])
            du[2] = u[1] * (28.0 - u[3]) - u[2]
            return du[3] = u[1] * u[2] - (8 / 3) * u[3]
        end
        u0 = [1.0; 0.0; 0.0]
        tspan = (0.0, 100.0)
        prob = SciMLBase.ODEProblem(lorenz, u0, tspan)
        sol = SciMLBase.solve(prob, MATLABDiffEq.ode45())
        @test length(sol.t) > 0

        algs = [
            MATLABDiffEq.ode23
            MATLABDiffEq.ode45
            MATLABDiffEq.ode113
            MATLABDiffEq.ode23s
            MATLABDiffEq.ode23t
            MATLABDiffEq.ode23tb
            MATLABDiffEq.ode15s
        ]

        for alg in algs
            sol = SciMLBase.solve(prob, alg())
            @test length(sol.t) > 0
        end
    end
end
