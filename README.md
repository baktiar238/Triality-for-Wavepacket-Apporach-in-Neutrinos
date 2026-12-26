<h1 align="center">Mixed-State Triality in Wave-Packet Neutrino Oscillations</h1>

<p align="center">
  Wave–particle–entanglement–ignorance relation for MINOS, NOvA and DUNE baselines
</p>

<h2>Overview</h2>
<p>
  This code treats a time-averaged &nu;<sub>&mu;</sub> wave-packet state in matter as a
  mixed state of three flavor modes (e, &mu;, &tau;). For the bipartition
  &mu; | e&tau;, it evaluates the oscillation probabilities and the triality terms of
  Wu and Wang as functions of energy.
</p>

<p align="center">
  <code>P&#771;&sup2; + V&#771;&sup2; + (4/5)(&tau; + B&sup2;) = 1</code>
</p>

<p>
  The tangle is computed from the quantum Fisher information,
  <code>&tau; = F<sub>Q</sub>[&rho;, &Pi;<sub>&mu;</sub>]</code>, and checked against a
  direct numerical minimization of the convex roof. This equality holds for the
  single-excitation state and bipartition used here, not for tangle in general.
  Since B&sup2; is defined as the remainder, the unit sum is a check of the algebra,
  not an independent physics test.
</p>

<h2>Features</h2>
<ul>
  <li>Three-flavor oscillations in constant-density matter with Gaussian wave-packet damping</li>
  <li>Wave-packet and plane-wave curves at the same oscillation parameters</li>
  <li>Energy-bin averages, uniform in energy (no flux or resolution weighting)</li>
  <li>Numerical convex-roof test of the tangle</li>
</ul>

<h2>Requirements</h2>
<pre><code>pip install numpy scipy matplotlib</code></pre>

<h2>Usage</h2>
<pre><code>python triality.py</code></pre>
<p>
  Each plot window must be closed for the script to continue. The convex-roof check
  is the slowest step; reduce <code>N_STARTS</code> or <code>N_ENERGY</code> for a quick run.
</p>

<h2>Outputs</h2>
<table>
  <tr><th>File or output</th><th>Content</th></tr>
  <tr><td><code>MINOS_prob_triality.png</code></td><td>Probabilities and triality terms, MINOS</td></tr>
  <tr><td><code>NOvA_prob_triality.png</code></td><td>Probabilities and triality terms, NOvA</td></tr>
  <tr><td><code>DUNE_prob_triality.png</code></td><td>Probabilities and triality terms, DUNE</td></tr>
  <tr><td><code>convex_roof_vs_qfi.png</code></td><td>Convex roof compared with QFI</td></tr>
  <tr><td>Console</td><td>Energy-bin table and largest convex-roof difference</td></tr>
</table>

<h2>Input parameters</h2>
<table>
  <tr>
    <th></th><th>L (km)</th><th>&sigma;<sub>x</sub> (m)</th>
    <th>sin&sup2;&theta;<sub>23</sub></th><th>&Delta;m&sup2;<sub>31</sub> (eV&sup2;)</th>
    <th>Source</th>
  </tr>
  <tr><td>MINOS</td><td>735</td><td>6.551e-16</td><td>0.6603</td><td>2.321e-3</td><td>MINOS-only fit</td></tr>
  <tr><td>NOvA</td><td>810</td><td>2.812e-16</td><td>0.5971</td><td>2.336e-3</td><td>NOvA-only fit</td></tr>
  <tr><td>DUNE</td><td>1300</td><td>3.728e-16</td><td>0.6460</td><td>2.381e-3</td><td>Combined fit (prediction)</td></tr>
</table>
<p>
  The DUNE &delta;<sub>CP</sub> and constant matter density are assumed values.
  The fitting code is not part of this script.
</p>

<h2>Limitations</h2>
<ul>
  <li>No detector energy resolution and no parameter uncertainties</li>
  <li>Constant matter density</li>
  <li>The choice of flavor modes as subsystems is a modelling convention</li>
</ul>

<h2>References</h2>
<ol>
  <li>W. Wu and J. Wang, <i>Entropy</i> <b>22</b>, 813 (2020)</li>
  <li>S. Yu, <a href="https://arxiv.org/abs/1302.5311">arXiv:1302.5311</a></li>
  <li>G. T&oacute;th and D. Petz, <i>Phys. Rev. A</i> <b>87</b>, 032324 (2013)</li>
  <li>Earlier version of this study: <a href="https://arxiv.org/abs/2609.02975">arXiv:2609.02975</a></li>
</ol>

<h2>Author</h2>
<p>Baktiar, Kirori Mal College, University of Delhi</p>
