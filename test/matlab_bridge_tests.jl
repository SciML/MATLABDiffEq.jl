using MATLAB, MATLABDiffEq, SciMLBase, Test

struct MockMATLABSession
    workspace::Dict{Symbol, Any}
end

struct MockMATLABValue{T}
    value::T
end

function MATLAB.put_variable(session::MockMATLABSession, name::Symbol, value)
    session.workspace[name] = value
    return nothing
end

MATLAB.get_mvariable(session::MockMATLABSession, name::Symbol) =
    MockMATLABValue(session.workspace[name])
MATLAB.jvalue(variable::MockMATLABValue) = variable.value
MATLAB.jvector(variable::MockMATLABValue) = variable.value
MATLAB.jarray(variable::MockMATLABValue) = variable.value

const OPTIONS_COMMAND = "options = odeset('RelTol',reltol,'AbsTol',abstol);"

function MATLAB.eval_string(session::MockMATLABSession, command::String)
    workspace = session.workspace
    if startswith(command, "options = odeset(")
        workspace[:options_command] = command
        # A rejected command can leave old options in the workspace.
        if command == OPTIONS_COMMAND
            workspace[:options] = (workspace[:reltol], workspace[:abstol])
        end
    elseif command == "mxsol = ode45(diffeqf,tspan,u0,options);"
        workspace[:used_options] = workspace[:options]
        workspace[:mxsol] = workspace[:fixture]
    elseif startswith(command, "statsexists = isfield(")
        @test rstrip(command, ';') == "statsexists = isfield(mxsol,'stats')"
        workspace[:statsexists] = workspace[:encode_logical](haskey(workspace[:mxsol], :stats))
    elseif command == "mxsolstats = struct(mxsol.stats);"
        # A failed read of an absent field leaves any previous stats intact.
        if haskey(workspace[:mxsol], :stats)
            workspace[:mxsolstats] = workspace[:mxsol].stats
        end
    elseif command == "t = mxsol.x;"
        workspace[:t] = workspace[:mxsol].x
    elseif command == "u = mxsol.y';"
        workspace[:u] = permutedims(workspace[:mxsol].y)
    end
    return nothing
end

@testset "MATLAB solution statistics" begin
    prob = ODEProblem((u, p, t) -> -p[1] .* u, [1.0], (0.0, 1.0), [1.0])
    times = [0.0, 0.25, 0.5, 0.75, 1.0]
    samples = exp.(-times)
    result = (x = times, y = reshape(samples, 1, :))
    full_stats = Dict{String, Any}(
        "nfevals" => 19.0, "nsteps" => 5.0, "nfailed" => 1.0,
        "nsolves" => 11.0, "npds" => 3.0, "ndecomps" => 4.0
    )
    partial_stats = Dict{String, Any}("nfevals" => 7.0, "nsteps" => 2.0)
    session = MockMATLABSession(Dict{Symbol, Any}(:options => (1.0, 1.0)))
    get_session = () -> session

    fixtures = (
        ("full", (; result..., stats = full_stats), (1.0e-4, 1.0e-7), (19, 5, 1, 11, 3, 4)),
        ("missing", result, (1.0e-5, 1.0e-8), nothing),
        ("partial", (; result..., stats = partial_stats), (1.0e-6, 1.0e-9), (7, 2, 0, 0, 0, 0)),
        ("empty", (; result..., stats = Dict{String, Any}()), (1.0e-7, 1.0e-10), (0, 0, 0, 0, 0, 0)),
    )
    @testset "$shape" for (shape, encode_logical) in (
            ("Bool", identity),
            ("numeric scalar", Float64),
            ("logical matrix", flag -> fill(flag, 1, 1)),
            ("numeric matrix", flag -> fill(Int(flag), 1, 1)),
        )
        session.workspace[:encode_logical] = encode_logical
        @testset "$label" for (label, fixture, tolerances, expected) in fixtures
            session.workspace[:fixture] = fixture
            reltol, abstol = tolerances
            sol = SciMLBase.__solve(
                prob, MATLABDiffEq.ode45(), [], [], [], get_session;
                saveat = times[2:(end - 1)], reltol, abstol
            )

            @test session.workspace[:options_command] == OPTIONS_COMMAND
            @test session.workspace[:used_options] == tolerances
            @test session.workspace[:tspan] == times
            @test sol isa ODESolution
            @test sol.t == times
            @test only.(sol.u) ≈ samples
            if expected === nothing
                @test sol.stats === nothing
            else
                stats = sol.stats
                @test stats isa DEStats
                @test (stats.nf, stats.naccept, stats.nreject, stats.nsolve, stats.njacs, stats.nw) ==
                    expected
            end
        end
    end
end
