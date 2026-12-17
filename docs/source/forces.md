# External forces

The code implements several types of external forces that can be imposed on the system that can be used either to simulate tension exerted on DNA or simply to accelerate the formation of secondary or tertiary structure. External forces can be tricky to treat, especially in a dynamics simulation, since they are an external source of work. Care should be taken in adjusting the time step, thermostat parameters and such.

To enable external forces, one needs to specify `external_forces = true` in the input file and also supply an external force file to read from with the key `external_forces_file = <file>`.

The syntax of the external forces file is quite simple. Examples of such files can be found in the hairpin formation (`examples/HAIRPIN`) and pseudoknot formation (`examples/PSEUDOKNOT`) examples. Each force is specified within a block contained in curly brackets. Empty lines and lines beginning with an hash symbol (#) are ignored. Different forces require different keys to be present. If the file has the wrong syntax, oxDNA should print out a sensible error message while parsing the file.

````{note}
All forces act on the centre of mass of the nucleotides. Currently, it is not possible to exert forces on specific nucleotide sites (*e.g.* base or backbone) or to exert torques.
````

Forces of different kinds can be combined in the same simulation, but there is a maximum number of 15 external forces per particle for memory reasons. This can be manually overridden recompiling the code with a different value of the macro `MAX_EXT_FORCES` in `src/defs.h`.

The main external forces implemented in the code, together with their associated options, are presented below. The most important ones are also accompanied by a brief description and an example.

````{note}
If `external_forces_as_JSON = true`, the external forces file will be parsed as [JSON](https://www.json.org/). This can be useful when using tools that automatise the generation of the force file. Here is a working example:

```
{
   "force_1":{
      "type":"trap",
      "particle":"0",
      "stiff":"1.00",
      "pos0":"46.3113780977, 11.1604626391, 26.8730311801",
      "rate":"0.0",
      "dir":"0.,0.,-1."
   },
   "force_2":{
      "type":"trap",
      "particle":"99",
      "pos0":"83.1532046751, 15.950789638, 37.3071701142",
      "stiff":"1.0",
      "rate":"0.0",
      "dir":"0.,0.,1."
   }
}
```

Note that **all fields** should be escaped with double quotes.
````

## Common options

The following two options are supported by all forces and can be used by observables or by the [oxpy](oxpy/index.md) library to retrieve information from or set options of specific external forces:

* `[group_name = <string>]`: an identifier that can be used to group forces together. Used, for instance, by the `force_energy` observable.
* `[id = <string>]`: a unique identifier that can be used to refer to this specific external force.

## String

A string is implemented as a force that does not depend on the particle position. Its value can be constant or can change linearly with time. It is useful as it does not fluctuate with time. A force of this kind is specified with `type = string`. The relevant keys are: 

* `particle = <int>`: comma-separated list of indices of particles to apply the force to. A value of `-1` or `all` applies it to all particles. Entries separated by a dash "-" get expanded in a list of all the particles on a same strand comprised between the two indices. For instance, `particle = 1,2,5-7` applies the force to 1,2,5,6,7 if 5 and 7 are on the same strand.
* `F0 = <float>`: initial force.
* `rate = <float>`: growth rate of the force, in units of [oxDNA energy units / (oxDNA distance units * (MD/MC) steps].
* `dir = <float>,<float>,<float>`: direction of the force (automatically normalised by the code).
* `[dir_as_centre = <bool>]` if true the "dir" parameter will be interpreted as the origin of the force, so that the true direction will be `dir - p->pos`.

````{admonition} Example

The following bit of code will create an external force on the first nucleotide in the system starting at 1 simulation units (48.6 pN for DNA) and growing linearly with time at the rate of 1 simulation unit every {math}`10^6` time steps. The force will pull the nucleotide along the z direction.

	{
	type = string
	particle = 0
	F0 = 1.
	rate = 1e-6
	dir = 0., 0., 1.
	}

````

## Mutual Trap

This force is useful to form initial configurations. It is a harmonic force that at every moment pulls a particle towards a reference particle. It is possible to specify the separation at which the force will be 0.

````{warning}
Please note that the reference particle (`ref_particle` below) will not feel any force, thus making the name mutual trap somewhat misleading. If you want to have an actual *mutual* trap you will need to add a corresponding force on the reference particle.
````

A force of this kind is specified with `type = mutual_trap`. The relevant keys are: 

* `particle = <index>`: the particle on which to exert the force.
* `ref_particle = <index>`: particle to pull towards.
* `stiff = <float>`: stiffness of the trap.
* `r0 = <float>`: equilibrium distance of the trap.
* `PBC = <bool>`: (default: 0) If 0, calculate the distance between particles without considering periodic boundary conditions.
* `rate = <float>`: change `r0` by this much every time step.
* `stiff_rate = <float>`: change `stiff` by this much every time step.

`particle` and `ref_particle` each take one particle expression, using the same syntax as the list-valued `particle` keys on other forces. An integer, `last`, or a range that contains one particle is accepted. `all`, `-1`, a comma-separated list, and a range that contains more than one particle are rejected, as is any token the parser does not recognize. The rejection names the field. These keys are not interpreted by converting the text with `atof`, so an unrecognized token is not silently treated as particle 0.

````{warning}
PBC should almost always be set explicitly to 1. The only common exception is if you are simulating a single long strand where you want to pull the ends together.
````

````{admonition} Example

Here is an example, extracted from the pseudoknot formation example (`examples/PSEUDOKNOT`). This will pull particle 14 towards particle 39, favouring an equilibrium distance of 1.4 (which corresponds roughly to the minimum of the hydrogen bonding potential, not a coincidence). The same force with opposite sign is exerted on particle 39 through a separate force. It is not necessary to have both particles feel the force, but it usually works much better. 

	{
	type = mutual_trap
	particle = 14
	ref_particle = 39
	stiff = 1.
	r0 = 1.2
	}
	
	{
	type = mutual_trap
	particle = 39
	ref_particle = 14
	stiff = 1.
	r0 = 1.2
	}

````

````{note}
The two entries above act as a single spring with energy $\frac{1}{2} k (r - r_0)^2$, where $k$ is `stiff` and $r$ is the distance between the particles. Each entry assigns this full energy to its own `particle`, so the pair contributes $2U/N$ to [`force_energy`](observables.md#energy-associated-to-the-external-forces) by default and $2U$ with `per_particle = false`, where $U$ is the spring energy and $N$ is the particle count.

Two opposite entries form one spring when `stiff`, `r0` and `PBC` are exactly equal and `rate = stiff_rate = 0` on both entries. Each entry belongs to at most one pair, so $n$ matching entries in each direction give $n$ springs. An unmatched entry still assigns the full energy to its own `particle` only.

CPU VMMC uses this convention for move acceptance, [histogram extrapolation](umbrella_sampling.md) and parallel-tempering exchanges. It checks the pairs each sweep, so changing `stiff` through [oxpy](oxpy/index.md) between runs can create or break a pair. It warns about unmatched opposite static entries with different parameters.

The VMMC move in `sim_type = MC2` uses the same convention for acceptance, also when other moves, such as translations, displace an endpoint between VMMC attempts. The legacy DNA2 `salt_extrapolation` observable also counts each matched spring once when reweighting to a different temperature.
````

## Skew trap

`skew_trap` is an asymmetric version of the mutual trap: it pulls one particle toward a reference particle, but is softer on one side of `r0` than on the other. Its most common usage is to mimic small-molecule linkers with non-normal end-to-end length distributions. The potential is minus the logarithm of a [skew-normal distribution](https://en.wikipedia.org/wiki/Skew_normal_distribution). With $x = r - r_0$, where $r$ is the distance between the two particles, the potential is

$$
V(x) = -\ln\left[\frac{1}{\sqrt{2\pi}\,\sigma} e^{-x^2/2\sigma^2}\left(1 + \mathrm{erf}\left(\frac{\alpha x}{\sigma\sqrt{2}}\right)\right)\right].
$$

$\alpha$ sets the asymmetry. For $\alpha > 0$, the potential is soft for $r > r_0$ and steep for $r < r_0$ and reversed for $\alpha < 0$. With $\alpha = 0$ it would reduce to a mutual trap with `stiff` $= 1/\sigma^2$, but that value is rejected; use `mutual_trap` instead.

* `particle = <index>`: the particle on which to exert the force.
* `ref_particle = <index>`: particle to pull towards.
* `r0 = <float>`: reference distance of the trap. Because of the skew, the potential minimum is not at `r0`: it is shifted toward the soft side, by an amount that grows with `stdev` and $|\alpha|$.
* `stdev = <float>`: scale parameter $\sigma$, which sets the trap stiffness. Must be positive. The stiffness $V''(x)$ always lies between $1/\sigma^2$ and $(1+\alpha^2)/\sigma^2$. Far out on the soft side it tends to $1/\sigma^2$, so there the trap behaves like a `mutual_trap` with `stiff` $= 1/\sigma^2$. Far out on the steep side it tends to $(1+\alpha^2)/\sigma^2$. 
* `shape = <float>`: shape parameter $\alpha$. Must be non-zero. Positive means $r > r_0$ is soft, reversed for negative. 
* `PBC = <bool>`: (default: 0) if 0, ignore periodic boundary conditions when computing the distance.
* `rate = <float>`: (default: 0) change `r0` by this much every time step.

`particle` and `ref_particle` accept the same single-particle expressions as `mutual_trap`.

````{warning}
PBC should almost always be set explicitly to 1. 
````

````{note}
`stdev` and `shape` describe the shape of the potential, not the distance distribution you will measure. The sampled distribution is proportional to $e^{-V/k_BT}$, so it matches the skew-normal with these parameters only at $k_BT = 1$ (about 3000 K). At room temperature ($k_BT \approx 0.1$), the spread around the minimum is at most about $\sigma\sqrt{k_BT} \approx 0.3\,\sigma$, and smaller on the steep side. Choose `stdev` as you would choose `stiff` for a `mutual_trap` ($\sigma = 1/\sqrt{\mathrm{stiff}}$); a small `stdev` makes a very stiff trap, which can make the simulation unstable. 

As with `mutual_trap`, it is usually best to add a second force with `particle` and `ref_particle` swapped.
````

````{admonition} Example of a skew trip mimicking a DBCO-Azide linker

    {
    type = skew_trap
    particle = 0
    ref_particle = 15612
    r0 = 2.35
    stdev = 3
    shape = -15
    PBC = 1
    rate = 0
    }

````

## Constant trap

`constant_trap` pulls one particle toward one reference particle with a constant-magnitude force. `particle` and `ref_particle` use the same single-particle expressions as `mutual_trap`: an integer, `last`, or a range that resolves to one particle. `all`, `-1`, lists, wider ranges, and unrecognized tokens are rejected, and the error names the field.

* `particle = <index>`: the particle on which to exert the force.
* `ref_particle = <index>`: particle to pull towards.
* `stiff = <float>`: magnitude of the force.
* `r0 = <float>`: distance at which the force changes sign.
* `PBC = <bool>`: if 0, ignore periodic boundary conditions when computing the distance. Defaults to 0.

## Alignment field

`alignment_field` couples one particle's orientation to a fixed direction. `particle` is required. Omitting it is an error (`Mandatory key `particle' not found`); it is not a way to select every particle. The same single-particle expressions are accepted, and the same multi-particle and unrecognized values are rejected.

* `particle = <index>`: the particle whose orientation is used, and the particle the force is attached to.
* `v_idx = <int>`: which orientation vector to align. 0, 1 and 2 are `v1`, `v2` and `v3`; 3, 4 and 5 are the corresponding rows of the transpose. Must be in `0..5`.
* `F = <float>`: strength of the alignment potential.
* `dir = <float>,<float>,<float>`: target direction. The vector is normalised.

## Harmonic trap

This type of force implements an harmonic trap, of arbitrary stiffness, that can move linearly with time. It can be useful to fix the position of the nucleotides to simulate attachment to something or to implement (quasi) constant extension simulations.

A force of this kind is specified with `type = trap`. The relevant keys are:

* `particle = <int>`: comma-separated list of indices of particles to apply the force to. A value of `-1` or `all` applies it to all particles. Entries separated by a dash "-" get expanded in a list of all the particles on a same strand comprised between the two indices. For instance, `particle = 1,2,5-7` applies the force to 1,2,5,6,7 if 5 and 7 are on the same strand.
* `pos0 = <float, float, float>`: rest position of the trap.
* `stiff = <float>`: stiffness of the trap (the force is stiff * dx).
* `rate = <float>`: speed of the trap (length simulation units/time steps).
* `dir = <float>,<float>,<float>`: direction of movement of the trap. Used only if rate is non zero.

````{admonition} Example

Here is an example input for a harmonic trap acting on the third nucleotide constraining it to stay close to the origin. In this example the trap does not move (rate=0), but one could have it move at a constant speed along the direction specified by dir, in this case the x direction. 

	{
	type = trap
	particle = 2
	pos0 = 0., 0., 0.
	stiff = 1.0
	rate = 0.
	dir = 1.,0.,0.
	}

````

## Rotating harmonic trap

Same as the harmonic trap, with the exception that the trap position rotates in space with constant angular velocity. Several of these can be used e.g. to twist DNA.

A force of this kind is specified with `type = twist`. The relevant keys are:

* `particle = <int>`: comma-separated list of indices of particles to apply the force to. A value of `-1` or `all` applies it to all particles. Entries separated by a dash "-" get expanded in a list of all the particles on a same strand comprised between the two indices. For instance, `particle = 1,2,5-7` applies the force to 1,2,5,6,7 if 5 and 7 are on the same strand.
* `pos0 = <float>,<float>,<float>`: position of the trap when the rotation angle equals 0.
* `stiff = <float>`: stiffness of the trap (the force is stiff * dx).
* `rate = <float>`: angular velocity of the trap (length simulation units/time steps).
* `base = <float>`: initial phase of the trap.
* `axis = <float>,<float>,<float>`: rotation axis of the trap.
* `mask = <float>,<float>,<float>`: masking vector of the trap: the force vector will be element-wise multiplied by the masking vector.

````{admonition} Example

The following is an example input for a rotating trap acting on the first nucleotide forcing it to stay close to a point that starts at pos0 and then rotates around an axis containing the center point and parallel to the z axis. In this case we want to neglect the force component along the z-axis, so we set mask accordingly. 

	{
	type = twist
	particle = 0
	stiff = 1.00
	rate = 1e-5
	base = 0.
	pos0 = 15, 0.674909093169, 18.6187733563
	center = 13., 0.674909093169, 18.6187733563
	axis = 0, 0, 1
	mask = 1, 1, 0
	}

````

## Repulsion plane

This kind of external force implements a repulsion plane that constrains particles to stay on one side of it. It is implemented as a harmonic repulsion, but the stiffness can be made arbitrarily high to mimic a hard repulsion. The position of the plane can optionally move with a fixed velocity along its normal.

A force of this kind is specified with `type = repulsion_plane`. The relevant keys are:

* `particle = <int>`: comma-separated list of indices of particles to apply the force to. A value of `-1` or `all` applies it to all particles. Entries separated by a dash "-" get expanded in a list of all the particles on a same strand comprised between the two indices. For instance, `particle = 1,2,5-7` applies the force to 1,2,5,6,7 if 5 and 7 are on the same strand.
* `stiff = <float>`: stiffness of the repulsion.
* `dir = <float>,<float>,<float>`: the vector normal to the plane: it should point towards the half-plane where the repulsion is not acting.
* `position = <float>`: defines the position of the plane along the direction identified by the plane normal.
* `[v = <float>]`: the velocity with which the plane's position moves along the normal, defined in units of inverse number of steps (rather than simulation time, which is number of steps times `dt`). The sign of the velocity controls whether the position moves in the same or opposite direction given by the plane's normal. Defaults to `0`.
* `[end_position = <float>]`: If the position of the plane reaches this value, the plane will stop moving. Defaults to `1e6` (which practically means that the movement will never stop).

If direction is `dir`{math}` = (a,b,c)`, then the plane contains all the points {math}`(x,y,z)` that satisfy the equation: {math}`a x + b y + c z + {\rm position_t} = 0`, where {math}`{\rm position}_t = {\rm position} + v \cdot N_{\rm step}`, where $N_{\rm step}$ is the current time step.
Only nucleotides  with coordinates {math}`(x,y,z)` that satisfy {math}`a x + b y + c z + {\rm position}_t \lt 0` will feel the force.
The force exerted on a nucleotide is equal to `stiff` \* *D*, where {math}`D = | ax + by + cz + \mbox{position}_t| / \sqrt{a^2 + b^2 + c^2 }` is the distance of the nucleotide from the plane.
For nucleotides for which {math}`a x + b y + c z + {\rm position}_t \geq 0`, no force will be exerted.

````{admonition} Example

The following snippet defines a plane that acts on the whole system and will not exert any force on nucleotides with a positive x coordinate. A force proportional to 1 simulation unit \* x (48.6 pN \* x for DNA) will be exerted on all particles. 

	{
	type = repulsion_plane
	particle = -1
	stiff = 1.00
	dir = 1, 0, 0
	position = 0
	}

In the following example, the plane will move along the $x$ coordinate with a rate of $10^{-6}$ simulation units per time step until the plane's position becomes $10$, which will take $10 / 10^{-6} = 10^7$ steps.

    {
	type = repulsion_plane
	particle = -1
	stiff = 1.00
	dir = 1, 0, 0
	position = 0
    v = 1e-6
    end_position = 10
	}

````

## Attraction plane

This kind of external force implements an attraction plane that attracts particles towards the plane with a constant force component while constraining them to stay on one side using a repulsive force component (compare repulsion plane).
The repulsion is implemented as a harmonic interaction, but the stiffness can be made arbitrarily high to mimic a hard repulsion.
The attraction is implemented as a constant force defined as: stiffness * a, where a = 1 units of length.
Both attractive and repulsive component use the same stiffness value.

A force of this kind is specified with `type = attraction_plane`. The relevant keys are:

* `particle = <int>`: comma-separated list of indices of particles to apply the force to. A value of `-1` or `all` applies it to all particles. Entries separated by a dash "-" get expanded in a list of all the particles on a same strand comprised between the two indices. For instance, `particle = 1,2,5-7` applies the force to 1,2,5,6,7 if 5 and 7 are on the same strand.
* `stiff = <float>`: stiffness of the repulsion and strength of the attraction.
* `dir = <float>,<float>,<float>`: the vector normal to the plane: it should point towards the half-plane where the attraction is not acting.
* `position = <float>`: defines the position of the plane along the direction identified by the plane normal.

If direction is `dir`{math}`=(u,v,w)`, then the plane contains all the points {math}`(x,y,z)` that satisfy the equation: {math}`u x + v y + w z + {\rm position} = 0`.
Nucleotides with coordinates {math}`(x,y,z)` that satisfy {math}`u x + v y + w z + {\rm position} \ge 0` will feel a constant attraction force towards the plane equal to `stiff`.
Nucleotides with coordinates {math}`(x,y,z)` that satisfy {math}`u x + v y + w z + {\rm position} \lt 0` will feel a repulsion force equal to `stiff` \* *D*, where {math}`D = | ux + vy + wz + \mbox{position}| / \sqrt{u^2 + v^2 + w^2 }` is the distance of the nucleotide from the plane.

````{admonition} Example

The following snippet defines an attraction plane that acts on on all nucleotides, pulling them towards the YZ plane (x-direction at origin).
Particles with a positive x-coordinate are pulled towards the YZ plane by a constant force of 1 simulation unit \* x (48.6 pN \* x for DNA)
A restoring force proportional to 1 simulation unit \* x (48.6 pN \* x for DNA) is exerted on all particles with a negative x-coordinate, constraining them at the plane.

    {
    type = attraction_plane
    particle = -1
    stiff = 1.00
    dir = 1, 0, 0
    position = 0
    }

````

## Repulsive sphere

This force encloses particle(s) in a repulsive sphere. The repulsion force is harmonic.

A force of this kind is specified with `type = sphere`. The relevant keys are:

* `particle = <int>`: comma-separated list of indices of particles to apply the force to. A value of `-1` or `all` applies it to all particles. Entries separated by a dash "-" get expanded in a list of all the particles on a same strand comprised between the two indices. For instance, `particle = 1,2,5-7` applies the force to 1,2,5,6,7 if 5 and 7 are on the same strand.
* `stiff = <float>`: stiffness of the repulsion.
* `r0 = <float>`: radius of the sphere, in simulation units.
* `rate = <float>`: rate of growth of the radius. Note that the growth is linear in timesteps/MC steps, not reduced time units.
* `[center = <float>,<float>,<float>]`: centre of the sphere, defaults to `0,0,0`.

````{admonition} Example

The following snippet defines a repulsive sphere that acts on the first 50 nucleotides, confining them within a sphere of radius 6 centred in {math}`(10, 10, 10)`.

	{
	type = sphere
	particle = 0-50
	center = 10.0,10.0,10.0
	stiff = 10.0
	rate = 0.
	r0 = 6
	}

````

## Yukawa sphere

This force encloses particle(s) in a sphere that interacts through a purely repulsive [WCA](http://www.sklogwiki.org/SklogWiki/index.php/Weeks-Chandler-Andersen_reference_system_model) potential complemented by a Yukawa potential of the form {math}`A \exp(-r / \lambda)`, where {math}`A` is the interaction strength (which can be either positive or negative), {math}`r` is the distance between a particle and the sphere surface, {math}`\lambda` is the Debye length. The relevant keys are:

* `particle = <int>`: comma-separated list of indices of particles to apply the force to. A value of `-1` or `all` applies it to all particles. Entries separated by a dash "-" get expanded in a list of all the particles on a same strand comprised between the two indices. For instance, `particle = 1,2,5-7` applies the force to 1,2,5,6,7 if 5 and 7 are on the same strand.
* `radius = <float>`: radius of the sphere.
* `debye_A = <float>`: Strength the Yukawa interaction.
* `debye_length = <float>`: Debye length of the Yukawa interaction.
* `WCA_epsilon = <float>`: strength of the WCA repulsion, defaults to `1`.
* `WCA_sigma = <float>`: diameter of the WCA repulsion, defaults to `1`.
* `WCA_n = <int>`: exponent of the WCA repulsion, defaults to `6`.
* `[cutoff = <float>]`: cutoff of the interaction, defaults to four times the Debye length.
* `[center = <float>,<float>,<float>]`: centre of the sphere, defaults to `0,0,0`.

````{admonition} Example

The following snippet defines a Yukawa sphere that acts on all nucleotides, confining them within a sphere of radius 5 centred in {math}`(0, 0, 10)`. The WCA parameters are set to their defaults, while the Debye length and strength are `5` and `-10`, respectively.

	{
	type = yukawa_sphere
	radius = 5
    center = 0,0,10
	debye_length = 5
	debye_A = -10
	particle = all
	}

````

## COM

    stiff = <float>
        stiffness of the spring
    r0 = <float>
        equilibrium elongation of the spring
    com_list = <string>
        comma-separated list containing the ids of all the particles whose
        centre of mass is subject to the force
    ref_list = <string>
        comma-separated list containing the ids of all the particles whose
        centre of mass is the reference point for the force acting on the
        other group of particles

## LJ_wall

    dir = <float>,<float>,<float>
        the vector normal to the plane: it should point towards the half-plane
        where the repulsion is not acting.
    position = <float>
        defines the position of the plane along the direction identified by
        the plane normal.
    particle = <int>
        index of the particle on which the force shall be applied. If -1, the
        force will be exerted on all the particles.
    [stiff = <float>]
        stiffness of the repulsion. Defaults to 1.
    [sigma = <float>]
        "Diameter" of the wall. It effectively rescales the distance between
        particle and wall. Defaults to 1.
    [n = <int>]
        Exponent of the 2n-n generalized Lennard-Jones expression. Defaults to
        6.
    [only_repulsive = <bool>]
        If true, the interactio between particle and wall gets cut-off at the
        minimum, resulting in a purely-repulsive potential. Defaults to false.
    [generate_inside = <bool>]
        If true the wall-particle interaction may not diverge, even for
        negative distances. Useful when generating the starting configuration.
        Defaults to false

## Sawtooth

    particle = <int>
        particle to apply the force to. -1 applies it to all particles.
    F0 = <float>
        Initial force
    wait_time = <float>
        time interval over which the force is constant. Units are (MD/MC)
        steps.
    increment = <float>
        amount by which to increment the force every wait_time steps.

## repulsion_plane_moving

    stiff = <float>
        stiffness of the repulsion.
    dir = <float>,<float>,<float>
        the vector normal to the plane: it should point towards the half-plane
        where the repulsion is not acting.
    particle = <int>
        index(es) of the particle(s) on which the force shall be applied. Can
        be a list of comma-separated indexes. If -1, the force will be exerted
        on all the particles.
    ref_particle = <int>
        index(es) of the particle(s) whose position along the normal will be
        used to define the repulsive plane(s). Can be a list of comma-
        separated indexes.

## hard_wall

    dir = <float>,<float>,<float>
        the vector normal to the plane: it should point towards the half-plane
        that is allowed to the particles.
    position = <float>
        defines the position of the plane along the direction identified by
        the plane normal.
    particle = <int>
        index of the particle on which the force shall be applied. If -1, the
        force will be exerted on all the particles.
    [sigma = <float>]
        "Diameter" of the wall. It effectively rescales the distance between
        particle and wall. Defaults to 1.

## repulsive_sphere_moving

    particle = <int>
        index(es) of the particle(s) on which the force shall be applied. Can
        be a list of comma-separated indexes / ranges. If -1 or all, the force
        will be exerted on all the particles.
    stiff = <float>
        energy scale (used as ε) for the repulsive WCA-style interaction.
    r0 = <float>
        sphere radius at step 0 (in simulation units).
    rate = <float>
        radius growth per step: radius(step) = r0 + rate * step.
    [center = <float>,<float>,<float>]
        sphere center (used as default origin if origin is not provided).
        Defaults to 0,0,0.
    [origin = <float>,<float>,<float>]
        starting center position of the sphere. If omitted, defaults to center.
    [target = <float>,<float>,<float>]
        target center position of the sphere. Defaults to 0,0,0.
    [steps = <int>]
        number of MD steps over which the center linearly interpolates from
        origin -> target. If 0 (default), the sphere is static at origin.
    [move_steps = <int>]
        alias for steps.
    [r_ext = <float>]
        additional cutoff on the surface gap r = |pos-center| - radius.
        If r >= r_ext, no force is applied. Defaults to 1e10 (effectively off).

## repulsive_kepler_poinsot

    particle = <int>
        index(es) of the particle(s) on which the force shall be applied. Can
        be a list of comma-separated indexes / ranges. If -1 or all, the force
        will be exerted on all the particles.
    stiff = <float>
        energy/force scale for the repulsor (required).
    rate = <float>
        linear growth rate per step. A scale factor (1 + rate * step) is applied
        to apex/base/base_radius. Defaults to 0.
    [center = <float>,<float>,<float>]
        center of the star repulsor. Defaults to 0,0,0.
    [apex = <float>]
        spike tip distance along each icosahedral axis (from center).
        Defaults to 1.2. Must satisfy apex > base.
    [base = <float>]
        spike base plane distance along each axis (from center).
        Defaults to 0.7. Must satisfy base < apex.
    [base_radius = <float>]
        circumradius of the pentagon at the base plane. Defaults to 0.45.
        Must be > 0.
    [kappa = <float>]
        soft-max sharpness used to smoothly approximate the pentagon support
        function (bigger = sharper). Defaults to 25. If <= 0, it is reset to 25.