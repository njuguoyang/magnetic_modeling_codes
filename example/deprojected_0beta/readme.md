### Purpose and working flow for de-projection

This path contains the user files for de-projection in Cartesian coordinates
with MPI-AMRVAC version 3.0.

The files have to be used in combination with MPI-AMRVAC version 3.0. Download the
latest version and use the following Git command in a Git repository:

> cd ~/codes    
> git clone https://github.com/amrvac/amrvac.git    
> cd ~/codes/amrvac

The inverse projection is performed in the following steps:

(1) Prepare the projection parameters from the IDL procedure:

> example_vmf/02ambiguity_hmi/05projection.pro

Run `05projection.pro` in IDL and record the output values:

> Lcc, Bcc, B0

Here `Lcc`, `Bcc`, and `B0` are the three angles/parameters used by the
de-projection setup. Use the values exactly as output by the IDL procedure, with the
same units expected by `mod_usr.t`.

(2) Edit `mod_usr.t` and replace the numerical values of `phi00`, `lat00`, and
`B00` around lines 67–69 with the values obtained from `05projection.pro`:

> phi00 = Lcc    
> lat00 = Bcc    
> B00   = B0

(3) Set up `amrvac.par` for the de-projection run and make sure the
`aiconvert` executable has been built and is available in the run directory or
in `PATH`.

(4) Run the de-projection with:

> aiconvert amrvac.par 0 20

Note: refer to [amrvac.org](http://amrvac.org) for more information on how to
setup, make, and run AMRVAC.
