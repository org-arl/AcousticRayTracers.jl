using TestItems

@testitem "models" begin
  using UnderwaterAcoustics
  m = models()
  @test m isa Vector{Type{<:UnderwaterAcoustics.AbstractPropagationModel}}
  @test RaySolver ∈ m
  env = UnderwaterEnvironment(bathymetry = 20.0u"m", temperature = 27.0u"°C", salinity = 35.0u"ppt", seabed = SandySilt)
end

@testitem "raysolver-arrivals+ir" begin
  using UnderwaterAcoustics
  using UnderwaterAcoustics: distance
  env = UnderwaterEnvironment(bathymetry=20)
  pm = @inferred RaySolver(env)
  @test pm isa RaySolver
  tx = AcousticSource(0.0, -5.0, 1000.0)
  rx = AcousticReceiver(100.0, -10.0)
  arr = @inferred arrivals(pm, tx, rx)
  @test arr isa AbstractArray{<:UnderwaterAcoustics.RayArrival}
  @test length(arr) ≥ 7
  @test arr[1].t ≈ 0.0650 atol=0.0001
  @test arr[2].t ≈ 0.0657 atol=0.0001
  @test arr[3].t ≈ 0.0670 atol=0.0001
  @test all([arr[j].t > arr[j-1].t for j ∈ 2:7])
  @test abs(arr[1].ϕ) ≈ 0.01 atol=0.001
  @test real(arr[2].ϕ) < 0.0
  @test imag(arr[2].ϕ) ≈ 0.0
  @test all([abs(arr[j].ϕ) < abs(arr[j-1].ϕ) for j ∈ 2:7])
  @test [(arr[j].ns, arr[j].nb) for j ∈ 1:7] == [(0,0), (1,0), (0,1), (1,1), (1,1), (2,1), (1,2)]
  @test abs.([a.θᵣ for a ∈ arr]) ≈ abs.([a.θₛ for a ∈ arr])
  @test all([a.path[1] == (x=0.0, y=0.0, z=-5.0) for a ∈ arr])
  @test all([distance(a.path[end], (x=100.0, y=0.0, z=-10.0)) < 0.5 for a ∈ arr])
  ir1 = @inferred impulse_response(pm, tx, rx, 10000.0; abstime=false)
  ir2 = @inferred impulse_response(pm, tx, rx, 10000.0; abstime=true)
  @test ir1 isa AbstractVector{<:Complex}
  @test ir2 isa AbstractVector{<:Complex}
end

@testitem "raysolver-field" begin
  using UnderwaterAcoustics
  env = UnderwaterEnvironment(bathymetry = 20.0u"m", soundspeed = 1500.0u"m/s",
    seabed = FluidBoundary(water_density(), 1500.0u"m/s", 0.0))  # non-reflecting
  pm = @inferred RaySolver(env)
  d = (√1209.0)/4.0
  x = @inferred acoustic_field(pm, AcousticSource((x=0.0, z=-d), 1000.0), AcousticReceiver((x=100.0, z=-d)))
  @test x isa Complex
  @test abs(x) ≈ 0.0 atol=0.0002
  x′ = @inferred acoustic_field(pm, AcousticSource((x=0.0, z=-d), 1000.0), AcousticReceiver((x=100.0, z=-d)); mode=:incoherent)
  @test x′ isa Complex
  @test imag(x′) == 0.0
  @test abs(x′) > 1/100.0
  d = (√2409.0)/8.0
  x = @inferred acoustic_field(pm, AcousticSource((x=0.0, z=-d), 1000.0), AcousticReceiver((x=100.0, z=-d)))
  @test abs(x) > abs(x′)
  y = @inferred transmission_loss(pm, AcousticSource((x=0.0, z=-d), 1000.0), AcousticReceiver((x=100.0, z=-d)))
  @test -10 * log10(abs2(x)) ≈ y atol=0.1
  x = @inferred acoustic_field(pm, AcousticSource((x=0.0, z=-d), 1000.0), AcousticReceiver((x=100.0, z=-d)); mode=:incoherent)
  @test abs(x) ≈ abs(x′) atol=0.0001
  y = @inferred transmission_loss(pm, AcousticSource((x=0.0, z=-d), 1000.0), AcousticReceiver((x=100.0, z=-d)); mode=:incoherent)
  @test -10 * log10(abs2(x)) ≈ y atol=0.1
  tx = @inferred AcousticSource((x=0.0, z=-5.0), 1000.0)
  x1 = @inferred acoustic_field(pm, tx, AcousticReceiver((x=100.0, z=-5.0)))
  x2 = @inferred acoustic_field(pm, tx, AcousticReceiver((x=100.0, z=-10.0)))
  x3 = @inferred acoustic_field(pm, tx, AcousticReceiver((x=100.0, z=-15.0)))
  x = @inferred acoustic_field(pm, tx, [AcousticReceiver((x=100.0, z=-d)) for d ∈ 5.0:5.0:15.0])
  @test x isa AbstractVector
  @test [x1, x2, x3] == x
  x = @inferred acoustic_field(pm, tx, AcousticReceiverGrid2D(100.0:100.0, -5.0:-5.0:-15.0))
  @test x isa AbstractMatrix
  @test size(x) == (1, 3)
  @test [x1 x2 x3] ≈ x atol=0.1
  x = @inferred acoustic_field(pm, tx, AcousticReceiverGrid2D(100.0:10.0:120.0, -5.0:-5.0:-15.0))
  @test x isa AbstractMatrix
  @test size(x) == (3, 3)
  @test [x1, x2, x3] ≈ x[1,:] atol=0.1
  x1 = @inferred transmission_loss(pm, tx, AcousticReceiver(100.0, -5.0))
  x2 = @inferred transmission_loss(pm, tx, AcousticReceiver(100.0, -10.0))
  x3 = @inferred transmission_loss(pm, tx, AcousticReceiver(100.0, -15.0))
  x = @inferred transmission_loss(pm, tx, [AcousticReceiver(100.0, -d) for d ∈ 5.0:5.0:15.0])
  @test x isa AbstractVector
  @test [x1, x2, x3] == x
  x = @inferred transmission_loss(pm, tx, AcousticReceiverGrid2D(100.0:100.0, -5.0:-5.0:-15.0))
  @test x isa AbstractMatrix
  @test size(x) == (1, 3)
  @test all(abs.([x1 x2 x3] - x) .< 1.5)
  x = @inferred transmission_loss(pm, tx, AcousticReceiverGrid2D(100.0:10.0:120.0, -5.0:-5.0:-15.0))
  @test x isa AbstractMatrix
  @test size(x) == (3, 3)
  @test all(abs.([x1, x2, x3] - x[1,:]) .< 1.5)
end

@testitem "raysolver-phase" begin
  using UnderwaterAcoustics
  median(v) = sort(v)[(end + 1) ÷ 2]
  f = 1000.0
  ω = 2π * f
  phase_error(x, y) = abs(rad2deg(angle(x / y)))
  env = UnderwaterEnvironment(bathymetry=50.0, soundspeed=1500.0, seabed=FluidBoundary(1900.0, 1700.0, 0.0))
  tx = AcousticSource(0.0, -20.0, f)
  rxs = [AcousticReceiver(r, -30.0) for r ∈ 100.0:100.0:2000.0]
  pm = RaySolver(env)
  x = [acoustic_field(pm, tx, rx) for rx ∈ rxs]
  x_sum = [sum(a -> a.ϕ * cis(-ω * a.t), arrivals(pm, tx, rx)) for rx ∈ rxs]
  @test x_sum ≈ x
  x_ref = [acoustic_field(PekerisRayTracer(env; max_bounces=32), tx, rx) for rx ∈ rxs]
  @test median(phase_error.(x, x_ref)) < 5
  @test median(phase_error.(x, conj.(x_ref))) > 45
  x_grid = acoustic_field(pm, tx, AcousticReceiverGrid2D(100.0:100.0:2000.0, -30.0:-1.0:-30.0))[:,1]
  @test median(phase_error.(x_grid, x)) < 5
  @test median(phase_error.(x_grid, conj.(x))) > 45
  # refracted arrivals carry only the caustic phase, +90° per caustic
  munk(z) = (z̃ = 2 * (-z - 1300) / 1300; 1500.0 * (1 + 0.00737 * (z̃ - 1 + exp(-z̃))))
  zs = 0.0:-50.0:-5000.0
  env = UnderwaterEnvironment(bathymetry=5000.0, soundspeed=SampledField(munk.(zs); z=zs),
    seabed=FluidBoundary(water_density(), 1500.0, 0.0))
  pm = RaySolver(env; min_angle=-15°, max_angle=15°)
  arr = arrivals(pm, AcousticSource(0.0, -1000.0, 50.0), AcousticReceiver(60e3, -1000.0); paths=false)
  phases = [rad2deg(angle(a.ϕ)) for a ∈ arr if a.ns == 0 && a.nb == 0]
  @test count(≈(90.0; atol=0.1), phases) == 2
  @test count(≈(180.0; atol=0.1), abs.(phases)) == 1
  @test length(phases) == 3
end

@testitem "raysolver-seamount-tl" begin
  using UnderwaterAcoustics
  bathy = SampledField([3000, 3000, 500, 3000, 3000]; x=[0, 10e3, 20e3, 30e3, 100e3])
  # FIXME although ssp should start at z=0, it starts at z=1e-6 because evaluation
  # of derivative in RaySolver at z=0 in the former case seems to cause an
  # exception only inside a @testitem, but causes no problems in a REPL or a script
  # Upstream bug: https://github.com/JuliaMath/Interpolations.jl/issues/645
  ssp = SampledField([
    1476.7, 1476.7, 1476.7, 1476.7, 1476.7, 1476.7, 1476.7, 1476.7, 1476.7, 1472.6, 1468.8,
    1467.2, 1471.6, 1473.6, 1473.6, 1472.7, 1472.2, 1471.6, 1471.6, 1472.0, 1472.7, 1473.1,
    1474.9, 1477.0, 1478.1, 1480.7, 1483.8, 1490.5, 1498.3, 1506.5]; z=[1e-6, -5, -10, -15, -20,
    -25, -30, -35, -38, -50, -70, -100, -140, -160, -170, -200, -215, -250, -300, -370, -450,
    -500, -700, -900, -1000, -1250, -1500, -2000, -2500, -3000])
  env = UnderwaterEnvironment(
    bathymetry = bathy,
    soundspeed = ssp,
    seabed = FluidBoundary(1.5*water_density(), 1550.0, dBperλ(0.5)))
  tx = AcousticSource((x=0, z=-18), 230.0)
  rxs = AcousticReceiverGrid2D(0:100:100000, -3000:15:0)
  pm = @inferred RaySolver(env; min_angle=-89°, max_angle=89°)
  xloss = @inferred transmission_loss(pm, tx, rxs; mode=:incoherent)
  @test size(xloss) == (1001, 201)
  @test xloss[200,50] > 150
  # reference values at the auto-nbeams default (4000-beam cap) with the
  # incoherent beam-width clamp and the knot transmission correction; BELLHOP
  # (gaussian beams, incoherent) gives 71.22 and 75.69 dB respectively
  @test xloss[50,50] ≈ 71.3 atol=0.5
  @test xloss[100,100] ≈ 75.8 atol=0.5end

@testitem "raysolver-eigenrays-blocked" begin
  # eigenray search behind blocking bathymetry (issue #31): adjacent fan rays
  # alternately hit or clear the seamount, so the raw depth error Δz(θ) is
  # discontinuous; the signature-grouped search must still find the multipath
  # families that make it past the seamount, stably across fan resolutions
  # (near-tangent skimming paths remain resolution-dependent and are not
  # asserted). A receiver deep in the geometric shadow sees only steep
  # multiple-bounce paths; a shallow receiver sees several families.
  using UnderwaterAcoustics
  bathy = SampledField([3000, 3000, 500, 3000, 3000]; x=[0, 10e3, 20e3, 30e3, 50e3])
  env = UnderwaterEnvironment(bathymetry=bathy, soundspeed=1500.0,
    seabed=FluidBoundary(1.5*water_density(), 1550.0, dBperλ(0.5)))
  tx = AcousticSource((x=0, z=-18), 230.0)
  rx = AcousticReceiver(40e3, -1500.0)
  for nb ∈ (537, 2000)
    pm = RaySolver(env; min_angle=-80°, max_angle=80°, nbeams=nb)
    arr = arrivals(pm, tx, rx)
    @test length(arr) ≥ 2
    sigs = [(a.ns, a.nb) for a ∈ arr]
    @test (1, 3) ∈ sigs && (2, 3) ∈ sigs
    @test all(abs(a.path[end].z - (-1500)) < 0.5 for a ∈ arr)
    @test all(abs(a.path[end].x - 40e3) < 0.5 for a ∈ arr)
    i = findfirst(==((1, 3)), sigs)
    @test arr[i].t ≈ 27.612 atol=1e-3
  end
  # shallow receiver: multiple families through the 500 m gap
  pm = RaySolver(env; min_angle=-80°, max_angle=80°, nbeams=2000)
  arr = arrivals(pm, tx, AcousticReceiver(40e3, -200.0))
  @test length(arr) ≥ 5
end

@testitem "raysolver-backscatter" begin
  using UnderwaterAcoustics
  # null test: with nothing to backscatter, arrivals match the default solver
  env = UnderwaterEnvironment(bathymetry=20)
  tx = AcousticSource(0.0, -5.0, 1000.0)
  rx = AcousticReceiver(100.0, -10.0)
  arr0 = arrivals(RaySolver(env), tx, rx)
  pm = @inferred RaySolver(env; backscatter=true)
  arr1 = arrivals(pm, tx, rx)
  @test length(arr1) ≥ 7
  for a0 ∈ arr0[1:7]
    @test any(a -> isapprox(a.t, a0.t; atol=1e-4) && isapprox(abs(a.ϕ), abs(a0.ϕ); rtol=0.05), arr1)
  end
  @test all(a -> abs(a.θᵣ) < π/2, arr1)
  # bathymetric "wall" behind the receiver: rays travel past the receiver,
  # reverse off the rigid slope (slope + surface bounce combinations) and
  # return as backscattered arrivals (|arrival angle| > π/2)
  bathy = SampledField([20, 20, 1]; x=[0, 85, 100])
  env2 = UnderwaterEnvironment(bathymetry=bathy, seabed=RigidBoundary, soundspeed=1500.0)
  tx2 = AcousticSource(0.0, -10.0, 1000.0)
  rx2 = AcousticReceiver(40.0, -10.0)
  pm2 = RaySolver(env2; backscatter=true, rmax=100.0)
  arr2 = arrivals(pm2, tx2, rx2)
  fwd = sort(filter(a -> abs(a.θᵣ) ≤ π/2, arr2); by=a->a.t)
  bck = sort(filter(a -> abs(a.θᵣ) > π/2, arr2); by=a->a.t)
  @test length(fwd) ≥ 3
  @test length(bck) ≥ 4
  @test fwd[1].t ≈ 40/1500 atol=1e-4                # direct arrival
  @test bck[1].t ≈ 0.1106 atol=1e-3                 # earliest wall echo
  @test bck[1].t > (2*85 - 40)/1500                 # slower than a straight retro-reflection
  @test abs(bck[1].ϕ) ≈ 0.0114 rtol=0.1             # echo amplitude
  @test abs(bck[1].ϕ) < abs(fwd[1].ϕ)               # weaker than the direct arrival
  # all eigenray paths (forward and backscattered) must end at the receiver
  @test all(a -> abs(a.path[end].x - 40) < 0.5 && abs(a.path[end].z + 10) < 0.5, arr2)
  # with default rmax (= query range), the wall at 85-100 m is outside the
  # domain and produces no echoes
  arr3 = arrivals(RaySolver(env2; backscatter=true), tx2, rx2)
  @test count(a -> abs(a.θᵣ) > π/2, arr3) == 0
  # wall to the LEFT of the source: echoes require rmin < 0 (mirrored fan)
  bathy4 = SampledField([2, 20, 20]; x=[-100, -80, 200])
  env4 = UnderwaterEnvironment(bathymetry=bathy4, seabed=RigidBoundary, soundspeed=1500.0)
  tx4 = AcousticSource(0.0, -10.0, 1000.0)
  rx4 = AcousticReceiver(50.0, -10.0)
  arr4a = arrivals(RaySolver(env4; backscatter=true), tx4, rx4)
  arr4b = arrivals(RaySolver(env4; backscatter=true, rmin=-100.0, rmax=100.0), tx4, rx4)
  @test count(a -> abs(a.θₛ) > π/2, arr4a) == 0
  @test count(a -> abs(a.θₛ) > π/2, arr4b) > 0
  @test all(a -> abs(a.path[end].x - 50) < 0.5 && abs(a.path[end].z + 10) < 0.5, arr4b)
end

@testitem "∂raysolver-backscatter" begin
  using UnderwaterAcoustics
  using DifferentiationInterface
  import ForwardDiff, FiniteDifferences
  fd = AutoFiniteDifferences(fdm=FiniteDifferences.central_fdm(5, 1))
  function ℳ((D, R, d1, d2, f, c))
    env = UnderwaterEnvironment(bathymetry = D, soundspeed = c, seabed = SandySilt)
    pm = RaySolver(env; backscatter=true)
    transmission_loss(pm, AcousticSource((x=0.0, z=-d1), f), AcousticReceiver((x=R, z=-d2)))
  end
  x = [20.0, 100.0, 5.0, 10.0, 5000.0, 1500.0]
  @test gradient(ℳ, AutoForwardDiff(), x) ≈ gradient(ℳ, fd, x) atol=1e-3
end

@testitem "raysolver-scatterers" begin
  using UnderwaterAcoustics
  if !isdefined(UnderwaterAcoustics, :Scatterer)
    # awaiting the UnderwaterAcoustics.jl scatterer API (rev 3)
    @test_skip false
  else
    # backscatter off a rigid circular scatterer: expect an arrival at
    # t ≈ (48 + 38) / 1500 (tx at 0, rx at 10, scatterer surface at 48)
    env = UnderwaterEnvironment(bathymetry = 40.0, soundspeed = 1500.0,
      scatterers = (Scatterer(Ellipse(50.0, -20.0, 2.0, 2.0), RigidBoundary),))
    tx = AcousticSource(0.0, -20.0, 5000.0)
    rx = AcousticReceiver(10.0, -20.0)
    pm = RaySolver(env; backscatter=true, rmax=60.0)
    arr = arrivals(pm, tx, rx)
    bsc = filter(a -> abs(a.θᵣ) > π/2, arr)
    @test any(a -> isapprox(a.t, 86/1500; atol=1e-3), bsc)
    # pressure-release scatterer: backscattered arrival flips phase by π
    env2 = UnderwaterEnvironment(bathymetry = 40.0, soundspeed = 1500.0,
      scatterers = (Scatterer(Ellipse(50.0, -20.0, 2.0, 2.0), PressureReleaseBoundary),))
    arr2 = arrivals(RaySolver(env2; backscatter=true, rmax=60.0), tx, rx)
    bsc2 = filter(a -> abs(a.θᵣ) > π/2, arr2)
    a1 = bsc[argmin([abs(a.t - 86/1500) for a ∈ bsc])]
    a2 = bsc2[argmin([abs(a.t - 86/1500) for a ∈ bsc2])]
    @test abs(angle(a1.ϕ / a2.ϕ)) ≈ π atol=0.1
    # anti-tunneling: a small scatterer (0.5 m radius) must still be detected
    env3 = UnderwaterEnvironment(bathymetry = 40.0, soundspeed = 1500.0,
      scatterers = (Scatterer(Ellipse(50.0, -20.0, 0.5, 0.5), RigidBoundary),))
    arr3 = arrivals(RaySolver(env3; backscatter=true, rmax=60.0), tx, rx)
    @test any(a -> abs(a.θᵣ) > π/2 && isapprox(a.t, (49.5 + 39.5)/1500; atol=1e-3), arr3)
    # shadow: coherent field behind the scatterer drops relative to no-scatterer case
    env4 = UnderwaterEnvironment(bathymetry = 40.0, soundspeed = 1500.0)
    rx2 = AcousticReceiver(60.0, -20.0)
    tl_free = transmission_loss(RaySolver(env4), tx, rx2)
    tl_shad = transmission_loss(RaySolver(env; backscatter=true, rmax=60.0), tx, rx2)
    @test tl_shad > tl_free
    # AD through scatterer geometry
    using DifferentiationInterface
    import ForwardDiff, FiniteDifferences
    fd = AutoFiniteDifferences(fdm=FiniteDifferences.central_fdm(5, 1))
    function ℳ((sx, sz, sa))
      envg = UnderwaterEnvironment(bathymetry = 40.0, soundspeed = 1500.0,
        scatterers = (Scatterer(Ellipse(sx, sz, sa, sa), RigidBoundary),))
      pmg = RaySolver(envg; backscatter=true, rmax=60.0)
      transmission_loss(pmg, AcousticSource((x=0.0, z=-20.0), 5000.0), AcousticReceiver((x=10.0, z=-20.0)))
    end
    x = [50.0, -20.0, 2.0]
    @test gradient(ℳ, AutoForwardDiff(), x) ≈ gradient(ℳ, fd, x) atol=1e-3
  end
end

@testitem "raysolver-curvature-benchmark" begin
  using UnderwaterAcoustics
  using UnderwaterAcoustics: absorption
  if !isdefined(UnderwaterAcoustics, :Scatterer)
    # awaiting the UnderwaterAcoustics.jl scatterer API (rev 3)
    @test_skip false
  else
    # verify the curved-boundary beam-spreading correction against the mirror
    # equation (geometric optics, independent of the solver's dynamic ray
    # tracing): a convex circular reflector transforms the in-plane wavefront
    # curvature as 1/ρ' = 1/s₁ + 2κ/sinθg
    c = 1500.0; f = 5000.0; a = 2.0; L = 50.0
    env = UnderwaterEnvironment(bathymetry=200.0, soundspeed=c,
      seabed=FluidBoundary(water_density(), c, 0.0),  # non-reflecting
      scatterers=(Scatterer(Ellipse(L, -100.0, a, a), RigidBoundary),))
    mid_temp = (minimum(env.temperature) + maximum(env.temperature)) / 2
    hmax = 200.0
    tx = AcousticSource(0.0, -100.0, f)
    pm = RaySolver(env; backscatter=true, rmax=100.0, nbeams=2000)
    function analytic_echo(txp, rxp)
      # specular point on the tx-facing half of the circle by Fermat
      path(u) = begin
        p = boundary_point(Ellipse(L, -100.0, a, a), u)
        hypot(p.x - txp[1], p.z - txp[2]) + hypot(p.x - rxp[1], p.z - rxp[2])
      end
      lo, hi = 0.25, 0.75
      φ = (√5 - 1) / 2
      for _ in 1:200
        m1 = hi - φ * (hi - lo); m2 = lo + φ * (hi - lo)
        path(m1) < path(m2) ? (hi = m2) : (lo = m1)
      end
      u = (lo + hi) / 2
      P = boundary_point(Ellipse(L, -100.0, a, a), u)
      n̂ = (x=(P.x - L)/a, z=(P.z + 100.0)/a)
      s₁ = hypot(P.x - txp[1], P.z - txp[2])
      s₂ = hypot(P.x - rxp[1], P.z - rxp[2])
      t̂ = ((P.x - txp[1])/s₁, (P.z - txp[2])/s₁)
      sinθg = abs(t̂[1]*n̂.x + t̂[2]*n̂.z)
      ρ′ = 1 / (1/s₁ + 2/(a*sinθg))          # mirror equation, convex
      q_rx = s₁ * (ρ′ + s₂) / ρ′             # in-plane spreading at receiver
      θ₀ = atan(P.z - txp[2], P.x - txp[1])
      D = s₁ + s₂
      A = √abs(cos(θ₀) * c / (rxp[1] * c * q_rx)) * absorption(f, D, env.salinity, mid_temp, hmax/2)
      (A=A, t=D/c)
    end
    # normal incidence through strongly oblique (sinθg ≈ 0.93)
    for rxp ∈ ((10.0, -100.0), (15.0, -92.0), (10.0, -70.0), (5.0, -60.0))
      arr = arrivals(pm, tx, AcousticReceiver(rxp[1], rxp[2]))
      ref = analytic_echo((0.0, -100.0), rxp)
      bck = filter(x -> abs(x.θᵣ) > π/2 && isapprox(x.t, ref.t; atol=2e-4), arr)
      @test !isempty(bck)
      if !isempty(bck)
        m = bck[argmin([abs(x.t - ref.t) for x ∈ bck])]
        @test abs(m.ϕ) ≈ ref.A rtol=1e-3
      end
    end
  end
end

@testitem "raysolver-boundary-curvature" begin
  using UnderwaterAcoustics
  if !isdefined(UnderwaterAcoustics, :∂)
    # awaiting the UnderwaterAcoustics.jl field derivative API
    @test_skip false
  else
    # ray-tube consistency: for a point source, the dynamic ray tracing q at
    # the end of a ray equals the perpendicular ray-tube width per unit launch
    # angle at fixed range. This must hold across
    # reflections off curved boundaries (curvature term) and off flat/curved
    # boundaries in a soundspeed-gradient medium (Müller cn/cs jump terms).
    import AcousticRayTracers
    struct ParabolicBathy <: UnderwaterAcoustics.PositionDependent
      D::Float64    # depth at x = xm
      xm::Float64
      R::Float64    # radius of curvature (> 0: seamount, < 0: basin)
    end
    (b::ParabolicBathy)(pos::XYZ) = b.D + (pos.x - b.xm)^2 / (2 * b.R)
    Base.minimum(b::ParabolicBathy) = b.R > 0 ? b.D : b.D - 100.0
    Base.maximum(b::ParabolicBathy) = b.R > 0 ? b.D + 100.0 : b.D
    struct ParabolicSurf <: UnderwaterAcoustics.PositionDependent
      a::Float64    # altitude at x = xm
      xm::Float64
      R::Float64
    end
    (s::ParabolicSurf)(pos::XYZ) = s.a + (pos.x - s.xm)^2 / (2 * s.R)
    Base.minimum(s::ParabolicSurf) = min(s.a, s.a + 100.0^2 / (2 * s.R))
    Base.maximum(s::ParabolicSurf) = max(s.a, s.a + 100.0^2 / (2 * s.R))
    function q_vs_raytube(env, θ; rmax=100.0, δ=1e-4)
      pm = RaySolver(env)
      tx = AcousticSource(0.0, -20.0, 5000.0)
      trace(ϕ) = AcousticRayTracers._trace(pm, tx, ϕ, rmax; aux=true)
      arr, aux, _ = trace(θ)
      @test arr.path[end].x ≈ rmax atol=0.1
      q = aux[end][2]
      z(ϕ) = trace(ϕ)[1].path[end].z
      dzdθ = (z(θ + δ) - z(θ - δ)) / 2δ
      # ray-centred normal convention makes q = -cos(θᵣ) ∂z/∂θ₀
      q, -cos(arr.θᵣ) * dzdθ
    end
    # curved bottom (seamount, convex into water), isovelocity
    env = UnderwaterEnvironment(bathymetry=ParabolicBathy(60.0, 50.0, 200.0),
      soundspeed=1500.0, seabed=RigidBoundary)
    q, qfd = q_vs_raytube(env, -deg2rad(40))
    @test q ≈ qfd rtol=1e-3
    # curved bottom (basin, concave into water), isovelocity
    env = UnderwaterEnvironment(bathymetry=ParabolicBathy(60.0, 50.0, -500.0),
      soundspeed=1500.0, seabed=RigidBoundary)
    q, qfd = q_vs_raytube(env, -deg2rad(40))
    @test q ≈ qfd rtol=1e-3
    # flat bottom, soundspeed gradient (tests the cn/cs jump terms alone)
    env = UnderwaterEnvironment(bathymetry=60.0,
      soundspeed=SampledField([1540.0, 1500.0]; z=[0.0, -60.0]), seabed=RigidBoundary)
    q, qfd = q_vs_raytube(env, -deg2rad(40))
    @test q ≈ qfd rtol=1e-3
    # curved bottom + soundspeed gradient (both corrections together); the SSP
    # spans deeper than the bottom so that rays never cross an SSP knot
    env = UnderwaterEnvironment(bathymetry=ParabolicBathy(60.0, 50.0, 200.0),
      soundspeed=SampledField([1540.0, 1490.0]; z=[0.0, -75.0]), seabed=RigidBoundary)
    q, qfd = q_vs_raytube(env, -deg2rad(40))
    @test q ≈ qfd rtol=1e-3
    # interior SSP knot inside the water column: rays crossing the gradient
    # discontinuity need a transmission correction to p (issue #24)
    env = UnderwaterEnvironment(bathymetry=60.0,
      soundspeed=SampledField([1540.0, 1510.0, 1500.0]; z=[0.0, -30.0, -60.0]),
      seabed=RigidBoundary)
    q, qfd = q_vs_raytube(env, -deg2rad(40))
    @test q ≈ qfd rtol=1e-3
    # edge knot: SSP sampled domain ends above the bottom, so the gradient
    # drops to zero (flat extrapolation) at the last knot, which rays cross
    # twice near the bottom bounce (the original issue #24 scenario)
    env = UnderwaterEnvironment(bathymetry=ParabolicBathy(60.0, 50.0, 200.0),
      soundspeed=SampledField([1540.0, 1506.7]; z=[0.0, -50.0]), seabed=RigidBoundary)
    q, qfd = q_vs_raytube(env, -deg2rad(40))
    @test q ≈ qfd rtol=1e-3
    # eigenray amplitudes across an interior knot, checked against BELLHOP
    # (AcousticsToolbox.jl, same environment; BELLHOP steps exactly onto SSP
    # breakpoints, so it applies the knot transmission correctly). The SSP
    # extends below the seafloor so that eigenray root-finding never evaluates
    # the interpolant derivative at the edge of the sampled domain
    env = UnderwaterEnvironment(bathymetry=60.0,
      soundspeed=SampledField([1540.0, 1510.0, 1500.0]; z=[0.0, -30.0, -65.0]),
      seabed=RigidBoundary)
    pm = RaySolver(env)
    arr = arrivals(pm, AcousticSource(0.0, -20.0, 5000.0), AcousticReceiver(100.0, -20.0))
    bellhop_ref = [(0, 0, 0.0099578), (1, 0, 0.0088374), (0, 1, 0.0079438), (1, 1, 0.0064032)]
    for (ns, nb, A) ∈ bellhop_ref
      k = findfirst(a -> a.ns == ns && a.nb == nb, arr)
      @test k !== nothing
      @test abs(arr[k].ϕ) ≈ A rtol=5e-3
    end
    # flat surface, soundspeed gradient (cn/cs jump terms, top reflection)
    env = UnderwaterEnvironment(bathymetry=200.0,
      soundspeed=SampledField([1540.0, 1500.0]; z=[0.0, -60.0]), seabed=RigidBoundary)
    # (looser tolerance: the FD reference is limited by ODE solver error near
    # the post-reflection restart at the surface)
    q, qfd = q_vs_raytube(env, deg2rad(30))
    @test q ≈ qfd rtol=5e-3
    # curved surface (local sag at x = 50, convex into water), isovelocity
    env = UnderwaterEnvironment(bathymetry=200.0, altimetry=ParabolicSurf(-0.5, 50.0, 400.0),
      soundspeed=1500.0, seabed=RigidBoundary)
    q, qfd = q_vs_raytube(env, deg2rad(30))
    @test q ≈ qfd rtol=1e-3
  end
end

@testitem "raysolver-seabed-knot" begin
  using UnderwaterAcoustics
  cases = (
    (UnderwaterEnvironment(bathymetry=200.0, seabed=SandySilt,
       soundspeed=SampledField([1520.0, 1490.0, 1510.0, 1511.0]; z=[0.0, -100.0, -200.0, -210.0])),
     UnderwaterEnvironment(bathymetry=200.0, seabed=SandySilt,
       soundspeed=SampledField([1520.0, 1490.0, 1510.0, 1512.0]; z=[0.0, -100.0, -200.0, -210.0])),
     AcousticSource(0.0, -90.0, 1000.0), AcousticReceiver(2000.0, -120.0)),
    (UnderwaterEnvironment(bathymetry=100.0, seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1499.0]; z=[0.0, -50.0, -100.0, -110.0])),
     UnderwaterEnvironment(bathymetry=100.0, seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1496.0]; z=[0.0, -50.0, -100.0, -110.0])),
     AcousticSource(0.0, -20.0, 1000.0), AcousticReceiver(500.0, -80.0)),
    (UnderwaterEnvironment(bathymetry=SampledField([100.0, 100.0, 200.0]; x=[0.0, 1500.0, 3000.0]), seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1530.0]; z=[0.0, -50.0, -100.0, -200.0])),
     UnderwaterEnvironment(bathymetry=100.0, seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1496.0]; z=[0.0, -50.0, -100.0, -110.0])),
     AcousticSource(0.0, -20.0, 1000.0), AcousticReceiver(1000.0, -80.0)),
    (UnderwaterEnvironment(bathymetry=SampledField([100.0, 100.0, 200.0]; x=[0.0, 1500.0, 3000.0]), seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1530.0]; z=[0.0, -50.0, -99.9995, -200.0])),
     UnderwaterEnvironment(bathymetry=100.0, seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1496.0]; z=[0.0, -50.0, -100.0, -110.0])),
     AcousticSource(0.0, -20.0, 1000.0), AcousticReceiver(1000.0, -80.0)),
    (UnderwaterEnvironment(bathymetry=SampledField([100.0, 100.0, 200.0]; x=[0.0, 1500.0, 3000.0]), seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1530.0]; z=[0.0, -50.0, -99.9999999, -200.0])),
     UnderwaterEnvironment(bathymetry=100.0, seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1496.0]; z=[0.0, -50.0, -100.0, -110.0])),
     AcousticSource(0.0, -20.0, 1000.0), AcousticReceiver(1000.0, -80.0)),
    (UnderwaterEnvironment(bathymetry=100.0, seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1530.0]; z=[0.0, -50.0, -99.9995, -200.0])),
     UnderwaterEnvironment(bathymetry=100.0, seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1496.0]; z=[0.0, -50.0, -100.0, -110.0])),
     AcousticSource(0.0, -20.0, 1000.0), AcousticReceiver(1000.0, -80.0)),
    (UnderwaterEnvironment(bathymetry=100.0, seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0]; z=[0.0, -50.0, -99.9995])),
     UnderwaterEnvironment(bathymetry=100.0, seabed=SandySilt,
       soundspeed=SampledField([1500.0, 1520.0, 1500.0, 1496.0]; z=[0.0, -50.0, -100.0, -110.0])),
     AcousticSource(0.0, -20.0, 1000.0), AcousticReceiver(1000.0, -80.0)),
  )
  for (env, ref, tx, rx) ∈ cases
    arr = arrivals(RaySolver(env), tx, rx; paths=false)
    arr0 = arrivals(RaySolver(ref), tx, rx; paths=false)
    @test length(arr) == length(arr0)
    @test count(a -> a.nb > 0, arr) ≥ 5
    for a ∈ arr
      m = filter(b -> (b.ns, b.nb) == (a.ns, a.nb), arr0)
      @test !isempty(m)
      isempty(m) && continue
      b = m[argmin([abs(b.t - a.t) for b ∈ m])]
      @test a.t ≈ b.t atol=1e-6
      @test abs(a.ϕ) ≈ abs(b.ϕ) rtol=1e-4
    end
  end
end

@testitem "∂raysolver" begin
  using UnderwaterAcoustics
  using DifferentiationInterface
  import ForwardDiff, FiniteDifferences
  fd = AutoFiniteDifferences(fdm=FiniteDifferences.central_fdm(5, 1))
  function ℳ₁((D, R, d1, d2, f, c))
    env = UnderwaterEnvironment(bathymetry = D, soundspeed = c, seabed = SandySilt)
    pm = RaySolver(env)
    transmission_loss(pm, AcousticSource((x=0.0, z=-d1), f), AcousticReceiver((x=R, z=-d2)))
  end
  function ℳ₂((D, R, d1, d2, f, c))
    env = UnderwaterEnvironment(bathymetry = D, soundspeed = c, seabed = SandySilt)
    pm = RaySolver(env)
    ir = impulse_response(pm, AcousticSource((x=0.0, z=-d1), f), AcousticReceiver((x=R, z=-d2)), 10000.0; abstime=true)
    sum(abs2, samples(ir))
  end
  x = [20.0, 100.0, 5.0, 10.0, 5000.0, 1500.0]
  ∇ℳ₁ = gradient(ℳ₁, fd, x)
  ∇ℳ₂ = gradient(ℳ₂, fd, x)
  @test gradient(ℳ₁, AutoForwardDiff(), x) ≈ ∇ℳ₁ atol=1e-3
  @test gradient(ℳ₂, AutoForwardDiff(), x) ≈ ∇ℳ₂ atol=1e-3
  x = [25.0, 200.0, 10.0, 8.0, 1000.0, 1540.0]
  ∇ℳ₁ = gradient(ℳ₁, fd, x)
  ∇ℳ₂ = gradient(ℳ₂, fd, x)
  @test gradient(ℳ₁, AutoForwardDiff(), x) ≈ ∇ℳ₁ atol=1e-3
  @test gradient(ℳ₂, AutoForwardDiff(), x) ≈ ∇ℳ₂ atol=1e-3
  # sampled (piecewise linear) SSP: gradients of a full trace w.r.t. the SSP
  # sample values, validated against an exact circular-arc tracer (rays in a
  # piecewise-linear profile are circular arcs, so both the endpoint and its
  # derivatives have closed forms; ForwardDiff through the closed form is
  # exact). An FD reference is unusable here (it picks up the derivative of
  # the ODE discretization error), and a hand-written DepthDependent SSP is
  # not equivalent either: knot events fire only for SampledField, so the
  # generic fallback integrates blindly across the ∂c kinks and its geometry
  # does not converge with solver tolerance.
  function exact_z(v::AbstractVector, zs, θ0, R; z3=-21.0)   # z3: depth of the third SSP node
    T = promote_type(eltype(v), typeof(zs), typeof(θ0), typeof(R))
    h2 = z3 + 10                         # (signed) thickness of the second layer
    cz(z) = z ≥ -10 ? v[1] + (v[2] - v[1]) * z / -10 : v[2] + (v[3] - v[2]) * (z + 10) / h2
    zofc(c, layer) = layer == 1 ? -10 * (c - v[1]) / (v[2] - v[1]) :
                                  h2 * (c - v[2]) / (v[3] - v[2]) - 10
    k = cos(θ0) / cz(T(zs))
    z = T(zs)
    u = T(sin(θ0))                       # sin of ray angle, positive up
    r = zero(T)
    for _ ∈ 1:100_000
      layer = z > -10 ? 1 : z < -10 ? 2 : (u < 0 ? 2 : 1)
      g = layer == 1 ? (v[2] - v[1]) / -10 : (v[3] - v[2]) / h2
      slope = -k * g                     # du/dr within the layer (circular arc)
      zb = u > 0 ? (layer == 1 ? zero(T) : T(-10)) :
                   (layer == 1 ? T(-10) : T(-20))
      s2 = 1 - (k * cz(zb))^2
      ub = s2 ≥ 0 ? T(sign(u)) * sqrt(s2) : T(NaN)
      Δrb = (ub - u) / slope
      Δrt = -u / slope                   # range to the turning point (u = 0)
      if isnan(ub) || Δrb < 0 || (Δrt > 0 && Δrt < Δrb)
        if r + 2Δrt ≥ R                  # turns inside the layer (symmetric arc)
          ur = u + slope * (R - r)
          return zofc(sqrt(1 - ur^2) / k, layer)
        end
        r += 2Δrt
        u = -u
        continue
      end
      if r + Δrb ≥ R
        ur = u + slope * (R - r)
        return zofc(sqrt(1 - ur^2) / k, layer)
      end
      r += Δrb
      u = ub
      z = zb
      (z == 0 || z == -20) && (u = -u)   # specular reflection
    end
    error("no convergence")
  end
  function ℳ₃(v; z3=-21.0)
    env = UnderwaterEnvironment(bathymetry = 20.0,
      soundspeed = SampledField([v[1], v[2], v[3]]; z=[0.0, -10.0, z3]),
      seabed = SandySilt)
    pm = RaySolver(env)
    tx = AcousticSource((x=0.0, z=-5.0), 5000.0)
    AcousticRayTracers._trace(pm, tx, -deg2rad(30), 100.0)[1].path[end].z
  end
  import AcousticRayTracers
  x = [1500.0, 1490.0, 1510.0]
  # SSP domain extending below the seafloor
  @test ℳ₃(x) ≈ exact_z(x, -5.0, -deg2rad(30), 100.0) atol=1e-3
  g = gradient(ℳ₃, AutoForwardDiff(), x)
  ge = gradient(v -> exact_z(v, -5.0, -deg2rad(30), 100.0), AutoForwardDiff(), x)
  @test g ≈ ge atol=1e-3
  # last SSP knot exactly on the bottom (issue #29): reflections there used to
  # pick up the Flat()-extrapolated ∂c = 0 and carry a systematic mm-scale
  # geometry offset; the clamped in-domain evaluation must match the analytic
  # trajectory, and (Interpolations.jl #645) must not trip on the domain edge
  @test ℳ₃(x; z3=-20.0) ≈ exact_z(x, -5.0, -deg2rad(30), 100.0; z3=-20.0) atol=1e-3
  g = gradient(v -> ℳ₃(v; z3=-20.0), AutoForwardDiff(), x)
  ge = gradient(v -> exact_z(v, -5.0, -deg2rad(30), 100.0; z3=-20.0), AutoForwardDiff(), x)
  @test g ≈ ge atol=1e-3
  # knot whose gradient jump is zero in the primal but nonzero under
  # perturbation of a sample value (issue #30): the below-seafloor node keeps
  # the same slope as the last water-column segment, so the trajectory (and
  # its exact gradient) match the z3=-20 edge-knot case, and the AD gradient
  # must not pick up spurious knot-event sensitivities
  function ℳ₄(v)
    env = UnderwaterEnvironment(bathymetry = 20.0,
      soundspeed = SampledField([v[1], v[2], v[3], v[3] + 2]; z=[0.0, -10.0, -20.0, -21.0]),
      seabed = SandySilt)
    pm = RaySolver(env)
    tx = AcousticSource((x=0.0, z=-5.0), 5000.0)
    AcousticRayTracers._trace(pm, tx, -deg2rad(30), 100.0)[1].path[end].z
  end
  @test ℳ₄(x) ≈ exact_z(x, -5.0, -deg2rad(30), 100.0; z3=-20.0) atol=1e-3
  g = gradient(ℳ₄, AutoForwardDiff(), x)
  @test g ≈ ge atol=1e-3
end

@testitem "raysolver-source-on-knot" begin
  using UnderwaterAcoustics
  # regression: a source depth coinciding exactly with an SSP knot used to make
  # the knot-crossing event fire at s = 0, aborting the solve with dt → 0
  # the SSP domain extends below the seafloor with a slope-continuous node
  # (an edge knot at the bottom trips JuliaMath/Interpolations#645 on
  # Dual-indexed edge evaluation; the added node introduces no new gradient
  # discontinuity)
  env = UnderwaterEnvironment(
    bathymetry = 100.0,
    soundspeed = SampledField([1500.0, 1490.0, 1495.0, 1496.0]; z=[0.0, -50.0, -100.0, -110.0]),
    seabed = SandySilt
  )
  pm = RaySolver(env)
  tx = AcousticSource(0.0, -50.0, 1000.0)          # exactly on the interior knot
  arr = arrivals(pm, tx, AcousticReceiver(1000.0, -20.0); paths=false)
  @test length(arr) > 0
  x = acoustic_field(pm, tx, AcousticReceiverGrid2D(100.0:100.0:1000.0, -90.0:10.0:-10.0))
  @test all(isfinite, abs.(x))
  # sibling case (issue #32): the SSP minimum sits exactly on the −50 knot, so
  # rays from the on-knot source turn exactly at the knot; a degenerate event
  # rootfind there used to abort the whole solve (dt → 0 / NaN state)
  env2 = UnderwaterEnvironment(
    bathymetry = 90.0,
    soundspeed = SampledField([1500.0, 1490.0, 1495.0]; z=[0.0, -50.0, -100.0]),
    seabed = RigidBoundary
  )
  pm2 = RaySolver(env2)
  arr2 = arrivals(pm2, tx, AcousticReceiver(1000.0, -20.0); paths=false)
  @test length(arr2) > 0
  @test all(isfinite(a.t) && isfinite(abs(a.ϕ)) for a ∈ arr2)
end
