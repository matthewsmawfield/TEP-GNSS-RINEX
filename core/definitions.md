## Appendix: Canonical TEP Definitions

This appendix states the canonical definitions used throughout the TEP corpus. Every paper in the series adopts these conventions unless an explicit deviation is noted.

### A.1 Matter Metric

The TEP framework operates on a single manifold with two metrics. Gravity is described by a Lorentzian metric $g_{\mu\nu}$; matter fields, clocks, and rulers couple to a causal matter metric $\tilde{g}_{\mu\nu}$. In isotropic covariant shorthand,

$$\tilde{g}_{\mu\nu} = A^2(\phi) g_{\mu\nu} + B(\phi) \nabla_\mu\phi \nabla_\nu\phi$$

where $\phi$ is the time field ($u \equiv \phi/M_{\text{Pl}}$), $A(\phi) = \exp(\beta_A\phi/M_{\text{Pl}})$ is the universal conformal factor, and $B(\phi)$ is a small disformal function consistent with multi-messenger constraints. Decomposed along the unit timelike cosmic chronometric flow $U_\mu \equiv -\nabla_\mu\theta/\sqrt{-\nabla_\alpha\theta\nabla^\alpha\theta}$ ($g^{\mu\nu}U_\mu U_\nu = -1$, orthogonal spatial projector $\Pi_{\mu\nu} = g_{\mu\nu} + U_\mu U_\nu$) fixed by the zero-degree-of-freedom slice-synchrony constraint $D_i u_{\text{drift}} = 0$, the canonical unified matter metric ($\sigma = 1$ Causal Area Reciprocity form) resolves into

$$\tilde{g}_{\mu\nu} = -A_{\text{loc}}^2(u_{\text{grav}}) U_\mu U_\nu + A_{\text{loc}}^{-2}(u_{\text{grav}}) A_{\text{sp}}^2(u_{\text{drift}}) \Pi_{\mu\nu} + B_{\text{eff}}(\phi,X)\!\left[\nabla_\mu\phi\nabla_\nu\phi - (U\cdot\nabla\phi)^2 U_\mu U_\nu\right],$$

preserving the local causal $1+1$ phase-space area per spatial axis ($A_{\text{loc}}^2 \times A_{\text{loc}}^{-2} = 1$, giving $\Phi_{\text{lens}} \equiv \Phi_{\text{dyn}}$ and $M_{\text{lens}}/M_{\text{dyn}} \equiv 1$) while separating the stationary baryon-sourced lapse $N_{\text{TEP}}(\mathbf x) = A_{\text{loc}}(u_{\text{grav}}(\mathbf x))N_{\text{GR}}(\mathbf x)$ from the secular matter-frame spatial ruler factor $A_{\text{sp}}(u_{\text{drift}}(t)) = \exp(-u_{\text{drift}}(t))$ on static gravitational 3-space $\gamma_{ij}(\mathbf x)$ ($c_{\text{GW}} \equiv c_\gamma$, shared tensor-electromagnetic action weight $F_{\text{TT}} = A_{\text{loc}}^2/A_{\text{sp}}$) and dressing the transverse disformal operator by canonical fluctuation stiffness $B_{\text{eff}}(u_{\text{grav}},\xi_{\text{grav}}) = (B_0/\Lambda_T^4) f_{\text{env}}(u_{\text{grav}})/[1 + P_{,X}(\xi_{\text{grav}})]$.

### A.2 Sector Mapping

| Sector | Physical effect | Coupling | Key bound |
|---|---|---|---|
| Conformal $A(\phi)$ | Clock rates, proper-time rescaling | Universal ($\beta_A$) | Cassini PPN-$\gamma$, redshift tests |
| Disformal $B(\phi)$ | Null-cone tilts, direction-dependent propagation | Small, environment-dependent | GW170817: $\|c_\gamma - c_g\|/c \lesssim 10^{-15}$ |
| Temporal Topology | Spatial/covariance structure of $\ln A(\phi)$ | Field configuration + gradient suppression | Clock/covariance correlation length $\lambda_T$ |

The conformal sector governs clock rates; the disformal sector governs cone tilts.

### A.3 Temporal Shear

The Temporal Shear is the gradient of the conformal factor:

$$\Sigma_\mu = \nabla_\mu \ln A(\phi) = (\beta_A/M_{\text{Pl}}) \nabla_\mu\phi$$

It measures the local rate of change of the conformal clock-rate rescaling. It is not a separate interaction: matter follows geodesics of the matter metric, and in Einstein-frame variables the shear appears as the anomalous acceleration that fifth-force searches and PPN tests conventionally parameterize.

### A.4 Temporal Topology

The spatial profile and coherence structure of the scalar field $\phi$ (equivalently, of $\ln A$). It describes how the scalar field is organised in space and time, including its correlation lengths, domain boundaries, and topological defects. The coherence length $\lambda_T$ is the characteristic scale over which the field remains correlated; at smaller separations the field behaves coherently, while at larger scales random-phase superposition suppresses the net observable effect.

### A.5 Screening

Screening is the continuous suppression of the locally observable Temporal Shear/source-charge sector, expressed through the conformal factor $\ln A(\phi)$, its gradient $\Sigma_\mu$, and its covariance $C_A$. It is not a binary on/off switch but a smooth, environment-dependent suppression governed by the operator

$$\Sigma_\mu^{\text{obs}} = \mathcal S_\Sigma(\mathcal E) \, \Sigma_\mu,$$

where $\mathcal E = \{\rho, \Phi/c^2, \text{source structure}, \text{ambient environment}, \text{boundary conditions}, z, \text{measurement channel}\}$. The screening factor $\mathcal S_\Sigma$ is not a density threshold; it is a smooth suppression of the locally active shear.

Quantities such as $\rho_T$, $R_T(M)$, $S_\oplus(r)$, compactness $\Phi/c^2$, local stellar density, geometric coherence length, and channel-specific response coefficients are domain-specific projections of $\mathcal E$, not independent screening mechanisms and not interchangeable universal thresholds. Each is an observational transfer model that parameterizes the same underlying operator in a regime-appropriate form.

The saturation scale $\rho_T \approx 20$ g/cm$^3$ is the characteristic geometric calibration scale at which the quartic clock-amplitude response $S_A(\rho) = \min[1, (\rho/\rho_T)^{1/3}]$ saturates ($R_T(M) = (3M/4\pi\rho_T)^{1/3}$). It is not a local binary density switch. Conversely, exterior gravitational-gradient (Temporal Shear) suppression across galaxies, wide binaries, and the Solar System is governed with zero free density parameters by the cosmic-drift acceleration threshold $g_t = c H_0 / (2|\beta_A|)$ through the drift-anchored kinetic invariant $\xi_{\text{grav}} = X_{\text{grav}}/\Lambda_T^4$ ($\Lambda_T^4 = M_{\text{Pl}}^2 H_{\text{drift}}^2 / c^2$) on $u_{\text{grav}} = \varphi - u_{\text{drift}}$. In planar galactic disks of stellar mass density $\rho_*$ and thin-disk scale height $z_d = 0.1 R_d$, planar Gauss acceleration $g_{\text{disk}} = 4\pi G \rho_* z_d = 2\pi G \Sigma_{\text{disk}}$ defines the parameter-free disk kinetic invariant $\xi_{\text{disk}} = g_{\text{disk}}^2 / (2 g_t^2)$ ($S_{\text{disk}} = [1 + \xi_{\text{disk}}]^{-1}$); at median spiral disk thickness $z_d \simeq 388$ pc, $g_{\text{disk}} = g_t$ evaluates directly to $\rho_* = g_t/(4\pi G z_d) \simeq 0.48\,M_\odot/\text{pc}^3$, eliminating any separate galactic transition-density parameter.

Recovery of GR in local tests is controlled by suppression of the observable shear/source-charge sector. Source structure, environmental state, and boundary conditions suppress the locally active shear sector in screened regimes.

#### A.5.1 Screening Domain Table

The following canonical definitions are provided so that every paper in the TEP series references a single, unambiguous screening ontology. The underlying physics is one continuous suppression operator $\mathcal S_\Sigma(\mathcal E)$; the domain-specific forms listed below are observational transfer models, not separate fundamental laws.

| Domain | Screening variable | Observable response | Paper |
|---|---|---|---|
| GNSS / Earth | terrestrial topology, $L_c$, $\rho_T$ | clock covariance | 1, 2, 3, 4 |
| Cepheids / H$_0$ | $\sigma^2/c^2$ drives, $S_{\text{disk}}(\xi_{\text{disk}}) S_{\text{group}}$ suppresses | period contraction, $H_0$ bias | 11 |
| Pulsars / clusters | cluster potential + two-branch $\Gamma_N/2$ kinetic scaling | spin-down residual | 10 |
| Wide binaries | $R_s = \sqrt{GM/g_t}$, embedded two-branch shear | velocity boost saturation | 13 |
| LLR | compactness + interior shielding | $\eta$ residual channel | 17 |
| JWST / high-$z$ | halo potential + drift-threshold suppression | age/mass inflation | 12 |
| Cosmology / C0 | $\mathcal S_\Sigma(\xi_{\text{grav}})$, late-time cosmic-web drift transport $\epsilon_T$ | redshift-distance transport | 26 |
| LHC / quantum | channel-specific response $\kappa_{\text{LHC}}$ | topological charge form factor | 20 |

Each entry uses a domain-appropriate parameterization of the same underlying operator $\mathcal S_\Sigma(\mathcal E)$. The LHC entry is explicitly marked as probing a channel-specific response under high-energy momentum transfer, not the macroscopic bulk-density screening that governs astrophysical and cosmological observables.

#### A.5.2 Screening Scales and Symbols

The following table lists the canonical screening-related symbols used across the TEP corpus, their meanings, and the papers in which they appear. This is provided to prevent symbol collisions and scale misattribution (e.g., $R_s$ for wide binaries vs $R_{\rm sol}$ for pulsar companion saturation).

| Symbol | Meaning | Defined in | Typical value / formula | Used in |
|---|---|---|---|---|
| $\rho_T$ | Temporal Topology amplitude-saturation scale | Paper 6 | $\approx 20$ g/cm$^3$ | Papers 6, 10, 11, 13, 17 |
| $\xi_{\rm disk}$ | Planar galactic-disk kinetic invariant (replaces retired $\rho_{\rm half}$) | Paper 0 / Paper 11 | $g_{\rm disk}^2/(2g_t^2)$, $g_{\rm disk} = 4\pi G \rho_* z_d$ ($g_{\rm disk}=g_t$ at $\rho_* \simeq 0.48\,M_\odot/\text{pc}^3$ for $z_d \simeq 388$ pc) | Paper 11 ($S_{\rm disk}$ for Cepheids) |
| $\rho_c$ | Macroscopic many-body suppression scale | retired lab-sector estimate | $\approx 20$ g/cm$^3$ (equivalent to $\rho_T$) | none (superseded by $\rho_T$) |
| $R_T$ | Geometric saturation radius | Paper 6 | $\left(3M / 4\pi\rho_T\right)^{1/3}$ | Papers 6, 13 |
| $R_s$ | Effective screening radius (wide binaries) | Paper 13 | $\sqrt{GM / g_t} \propto M^{1/2}$ | Paper 13 |
| $R_{\rm sol}$ | Companion saturation radius (pulsars) | Paper 10 | $\sim$ companion orbital scale | Paper 10 |
| $\lambda_T$ | GNSS correlation length / relaxation scale | Papers 1–3 | $\sim 4{,}200$ km | Papers 1–3, 4, 14 |
| $\rho_{\rm amb}$ | Ambient halo density | Context-dependent | $\sim 10^{-18}$ g/cm$^3$ (GC halo) | Papers 10, 11, 13 |
| $\rho_*$ | Local stellar mass density | Context-dependent | $\sim 0.01\text{–}1.8\,M_\odot/\text{pc}^3$ (galactic disk) | Paper 11 |
| $\Lambda_T$ | Cosmic-drift chronometric gradient scale (code alias $\Lambda_X$), $P_{,X}(\xi_{\rm grav})=k\sqrt{\xi_{\rm grav}}+2\xi_{\rm grav}$, $\xi_{\rm grav}=X_{\rm grav}/\Lambda_T^4$ | Paper 0 | $(M_{\rm Pl}H_{\rm drift}/c)^{1/2}$ ($g_t = cH_0/2$) | Papers 0, 4, 6, 7, 12, 13, 17, 26, 28 |
| $\lambda_{\rm quartic}$ | Quartic local relative-excursion coupling, $V_{\rm loc} = \lambda_{\rm quartic}M_{\rm Pl}^4 (\delta u)^4/4$ | Paper 0 | $7.526\times10^{-66}$ (Cassini branch; reference $7.526\times10^{-71}$) | Papers 0, 6, 7, 10, 22, 28 |
| $\Lambda_V$ | Equivalent potential normalization $\lambda_{\rm quartic}^{1/4}M_{\rm Pl}$ (derived, not independent) | Paper 6 | $\approx 127.5$ GeV | Papers 0, 6 |
| $\rho_{\rm sat}$ | Self-quenching density ($u_{\min}\sim 1$ crossing; temporal-well regime) | Paper 6 | $\sim 6\times10^{25}$ g/cm$^3$ (order-of-magnitude) | Papers 6, 28 |
| $u_{\min}$ | Density-set scalar equilibrium, $\lambda_{\rm quartic}M_{\rm Pl}^4 u_{\min}^3 = \rho\,e^{-u_{\min}}$ | Paper 0 | $\left(\rho/\lambda_{\rm quartic}M_{\rm Pl}^4\right)^{1/3}$ | Papers 0, 6, 7, 28 |
| $u_s$ | Master-potential plateau knee | Paper 0 | $\sim 10$ (nominal; closure scans 10–50) | Papers 0, 6, 28 |

Key distinction: planar galactic-disk suppression $S_{\rm disk}(\xi_{\rm disk}) = [1 + \xi_{\rm disk}]^{-1}$ follows directly from the cosmic-drift acceleration threshold $g_t = cH_0/2$ applied to planar disk acceleration $g_{\rm disk} = 4\pi G \rho_* z_d$, without introducing an independent density parameter. Globular clusters remain active because their internal accelerations lie in the low-$\xi_{\rm grav}$ two-branch regime ($g_{\rm eff} \propto \sqrt{g_N}$, giving $\Gamma_{\rm TEP} = \Gamma_N/2$). Conversely, $\rho_T \approx 20$ g/cm$^3$ is the geometric amplitude-saturation scale of the quartic interior equilibrium $u_{\min}(\rho)$; dense Solar-System bodies sit simultaneously in the high-$\xi_{\rm grav}$ quartic gradient-screened regime and the $\rho \sim \rho_T$ amplitude-saturated regime.

Scale-sector distinction: the scalar sector carries three anchored scales that must not be conflated — $\Lambda_T$ (the cosmic-drift chronometric gradient scale $\Lambda_T^4 = M_{\rm Pl}^2 H_{\rm drift}^2 / c^2$, anchored directly to $H_0$), $\lambda_{\rm quartic}\leftrightarrow\Lambda_V$ (the amplitude-sector potential normalization, anchored to the Cassini screening bound), and $\rho_T$ (the geometric calibration of $R_T(M)$, anchored to the GNSS correlation length). The energy-density reading $\rho_T^{1/4}\approx 96$ keV is not a field scale; the identification $\rho_T\equiv\Lambda_V^4$ is excluded by compact-object equilibria, Compton-resolution behaviour and Solar-System screening (Paper 6, Appendix C).

Symbol-overloading note: $\lambda$ carries several unrelated local meanings across the corpus — the quartic coupling $\lambda_{\rm quartic}$ above, the GNSS covariance length $\lambda_T$ (Papers 1–3, 6, 14), the $B(\phi)$ descent exponent in Paper 29 benchmark forms, and the affine parameter on geodesics (Paper 28). Manuscript-local definitions govern; where a single paper uses more than one meaning it disambiguates explicitly (Paper 6 writes the covariance length $\lambda_T$ alongside the quartic coupling).

### A.6 Observable Response Coefficient

An observable response coefficient, denoted $\kappa$ with an appropriate subscript (e.g. $\kappa_{\text{Cep}}$, $\kappa_{\text{MSP}}$), is a domain-level empirical transfer coefficient that maps a TEP field structure to a specific observable shift in a given experiment. It is not a bare microscopic coupling; it absorbs the combined effect of local screening, instrument bandwidth, calibration conventions, and systematic residuals. Different experiments constrain different response coefficients, and the same underlying $\beta_A$ can manifest through different $\kappa$ values in different domains.

### A.7 Synchronization Holonomy

The residual non-closure of synchronization transport around a closed loop, after subtraction of the full GR, kinematic, clock-scale, and reference-frame synchronization model:

$$H_{\rm resid}(C) \equiv \oint_C (\tilde{\sigma} - \sigma_{\rm GR}) = \iint_\Sigma (\tilde{F} - F_{\rm GR})$$

where $\sigma_{\rm GR}$ includes the standard Sagnac, gravitomagnetic/Lense--Thirring, Shapiro, gravitational-redshift, station-motion, clock-scale, and reference-frame contributions. In an isotropic conformal frame (or in coordinates comoving with $U^\mu$ at zero ADM shift when $A_{\rm loc} \neq A_{\rm sp}$), $\tilde{\sigma}_i = \tilde{g}_{0i}/\tilde{g}_{00}$ reduces to $\sigma_i^{\rm GR}$; this residual vanishes in SR/GR and in the purely conformal sector ($B=0$), becoming nonzero only with disformal corrections ($B \neq 0$) or other non-exact transport structure.

This quantity is invariant under admissible synchronization re-gaugings because the matter-frame connection $\tilde\sigma$ and the corresponding GR reference connection $\sigma_{\rm GR}$ shift by the same exact one-form, leaving the residual connection $\Delta\sigma=\tilde\sigma-\sigma_{\rm GR}$ unchanged. In the conformal-only limit ($B = 0$), the scalar contribution to closed-loop transport is generated by the exact one-form $d \ln A$, so $\oint_C d \ln A = 0$ and $H_{\rm resid}$ vanishes at leading order. A non-zero $H_{\rm resid}$ requires the disformal sector, non-metricity, or other explicitly non-exact transport structure.

Configurations in which $C$ does not bound a smooth surface — non-simply-connected transport, or a connection that is locally closed but not globally exact — are not described by this Stokes expression and are treated as a separate topological case.
