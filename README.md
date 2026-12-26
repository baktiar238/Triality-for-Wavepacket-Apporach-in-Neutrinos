<h1 align="center">Triality Relations in Wave-Packet Neutrino Oscillations</h1>

<p align="center">
  Wave-packet fits to MINOS and NOvA data, mixed-state complementarity and the exact tangle,
  with predictions for DUNE
</p>

<p><b>Author:</b> Baktiar, Kirori Mal College, University of Delhi</p>

<h2>Contents</h2>
<ol>
  <li>Files and usage</li>
  <li>Theory</li>
  <li>Wave-packet width fit</li>
  <li>Triality inputs</li>
  <li>Figures</li>
  <li>Energy-bin results</li>
  <li>Convex-roof validation</li>
  <li>Limitations and references</li>
</ol>

<h2>1. Files and usage</h2>
<table>
  <tr><th>File</th><th>Purpose</th></tr>
  <tr><td><code>wavepacket.py</code></td><td>Fits the wave-packet width &sigma;<sub>x</sub> to MINOS and NOvA data</td></tr>
  <tr><td><code>Triality_PW_vs_WP.py</code></td><td>Probabilities, triality terms, energy bins, convex-roof check</td></tr>
  <tr><td><code>*.png</code></td><td>Output figures of <code>Triality_PW_vs_WP.py</code></td></tr>
  <tr><td><code>LICENSE</code></td><td>License terms</td></tr>
</table>

<pre><code>pip install numpy scipy matplotlib pandas openpyxl
python wavepacket.py
python Triality_PW_vs_WP.py</code></pre>

<p>
  <code>wavepacket.py</code> reads two Excel files that are <b>not included</b> here:
  the MINOS data (columns: energy in GeV, mean, upper value, lower value) and the NOvA
  data (columns 1, 2, 7, 8: energy, mean, upper error, lower error). Edit the two file
  paths in the script before running it.
</p>
<p>
  The triality script uses the fitted values entered by hand, so it runs without the data.
  Close each plot window to continue. The convex-roof check is slow; reduce
  <code>N_STARTS</code> or <code>N_ENERGY</code> for a quick run.
</p>

<h2>2. Theory</h2>

<h3>2.1 State</h3>
<p>
  A &nu;<sub>&mu;</sub> wave packet is propagated through constant-density matter and
  integrated over the unmeasured time of flight. With matter eigenvalues
  &lambda;<sub>j</sub> and eigenvectors W,
</p>
<pre><code>F_ab = sum_jk W_aj W*_mj W*_bk W_mk exp[-i(lam_j - lam_k)L] exp(-D_jk)
D_jk = [ (lam_j - lam_k) L / (2 sqrt2 E sigma_x) ]^2</code></pre>
<p>
  Here m denotes the muon flavor, and P(&nu;<sub>&mu;</sub>&rarr;&nu;<sub>&beta;</sub>) =
  F<sub>&beta;&beta;</sub>. Flavors are treated as modes |e &mu; &tau;&gt;, and only
  |100&gt;, |010&gt; and |001&gt; are occupied. The bipartition is &mu; | e&tau;.
</p>

<h3>2.2 Generalized relation (Wu and Wang)</h3>
<p>Subsystem 1 is the &mu; mode (n = 2) and subsystem 2 the (e, &tau;) modes (n = 4).</p>
<pre><code>P1^2 = (1 - 2 F_mm)^2                          V1^2 = 0
P2^2 = (4/3)(F_ee^2 + F_mm^2 + F_tt^2 - 1/4)   V2^2 = (8/3)|F_et|^2
P~^2 = (2/5) P1^2 + (3/5) P2^2                 V~^2 = (3/5) V2^2
B^2  = 4 F_mm(1 - F_mm) + 2(F_ee F_tt - |F_et|^2) - tau

P~^2 + V~^2 + (4/5)(tau + B^2) = 1</code></pre>
<table>
  <tr><th>Term</th><th>Meaning</th></tr>
  <tr><td>P~&sup2;</td><td>Weighted predictability</td></tr>
  <tr><td>V~&sup2;</td><td>Weighted visibility</td></tr>
  <tr><td>&tau;</td><td>Tangle (entanglement) across &mu; | e&tau;</td></tr>
  <tr><td>B&sup2;</td><td>Separable uncertainty (ignorance)</td></tr>
</table>
<p>
  B&sup2; is defined as the remainder, so the unit sum checks the algebra and is not an
  independent physics test. For a plane wave the state is pure and B = 0.
</p>

<h3>2.3 Tangle: convex roof and quantum Fisher information</h3>
<pre><code>tau(rho) = min sum_i p_i C^2(psi_i),   rho = sum_i p_i |psi_i&gt;&lt;psi_i|
C^2(psi_i) = 4 s_i (1 - s_i) = 4 Var(Pi_mu),   s_i = |&lt;010|psi_i&gt;|^2</code></pre>
<p>
  Four times the convex roof of a variance is the quantum Fisher information (Yu).
  Therefore, for this state and bipartition,
</p>
<pre><code>tau = F_Q[rho, Pi_mu] = 4 sum_(a&lt;b) (g_a - g_b)^2 / (g_a + g_b) q_a q_b</code></pre>
<p>
  g<sub>a</sub> are the eigenvalues of &rho;, q<sub>a</sub> = |&lt;010|g<sub>a</sub>&gt;|&sup2;,
  and pairs with g<sub>a</sub> + g<sub>b</sub> = 0 are omitted. This equality is not a
  general property of the tangle.
</p>

<h2>3. Wave-packet width fit</h2>
<p>
  Each survival-probability point is converted to an effective event number,
  N = (P/&sigma;)&sup2;, and fitted with a Poisson &chi;&sup2; with a 5% normalisation
  prior per experiment. No external priors on the oscillation parameters are used.
  &sigma;<sub>x</sub> is scanned on 50 points from 1e-18 to 1e-12 m, while
  sin&sup2;&theta;<sub>23</sub>, &Delta;m&sup2;<sub>31</sub> and the normalisation are
  refitted at each point. The combined fit shares &sigma;<sub>x</sub>,
  sin&sup2;&theta;<sub>23</sub> and &Delta;m&sup2;<sub>31</sub>.
</p>
<table>
  <tr><th></th><th>MINOS</th><th>NOvA</th><th>Combined</th></tr>
  <tr><td>Data points</td><td>28</td><td>17</td><td>45</td></tr>
  <tr><td>Best-fit &sigma;<sub>x</sub> (m)</td><td>6.551e-16</td><td>2.812e-16</td><td>3.728e-16</td></tr>
  <tr><td>sin&sup2;&theta;<sub>23</sub></td><td>0.6603</td><td>0.5971</td><td>0.6460</td></tr>
  <tr><td>&Delta;m&sup2;<sub>31</sub> (eV&sup2;)</td><td>2.321e-3</td><td>2.336e-3</td><td>2.381e-3</td></tr>
  <tr><td>&chi;&sup2; minimum</td><td>30.87</td><td>19.59</td><td>51.82</td></tr>
  <tr><td>&Delta;&chi;&sup2; of plane wave</td><td>about 6.0</td><td>2.0</td><td>7.2</td></tr>
  <tr><td>90% CL on &sigma;<sub>x</sub> (m)</td><td>[2.1e-16, 1.5e-15]</td><td>&gt; 2.8e-16</td><td>[2.8e-16, 1.5e-15]</td></tr>
</table>
<p>
  The preference for a finite width is moderate, and NOvA alone allows the plane wave.
  For MINOS the &Delta;&chi;&sup2; is read from the plateau of the profile, since the
  direct plane-wave minimisation (6.55) appears to stop in a local minimum.
</p>

<h2>4. Triality inputs</h2>
<table>
  <tr><th></th><th>MINOS</th><th>NOvA</th><th>DUNE</th></tr>
  <tr><td>L (km)</td><td>735</td><td>810</td><td>1300</td></tr>
  <tr><td>Density (g/cm&sup3;)</td><td>2.6</td><td>2.85</td><td>2.848</td></tr>
  <tr><td>&sigma;<sub>x</sub> (m)</td><td>6.551e-16</td><td>2.812e-16</td><td>3.728e-16</td></tr>
  <tr><td>sin&sup2;&theta;<sub>12</sub></td><td>0.310</td><td>0.307</td><td>0.307</td></tr>
  <tr><td>sin&sup2;&theta;<sub>13</sub></td><td>0.0224</td><td>0.0210</td><td>0.0210</td></tr>
  <tr><td>sin&sup2;&theta;<sub>23</sub></td><td>0.6603</td><td>0.5971</td><td>0.6460</td></tr>
  <tr><td>&Delta;m&sup2;<sub>21</sub> (eV&sup2;)</td><td>7.39e-5</td><td>7.53e-5</td><td>7.53e-5</td></tr>
  <tr><td>&Delta;m&sup2;<sub>31</sub> (eV&sup2;)</td><td>2.321e-3</td><td>2.336e-3</td><td>2.381e-3</td></tr>
  <tr><td>&delta;<sub>CP</sub></td><td>0</td><td>0.82&pi;</td><td>&minus;0.5&pi;</td></tr>
</table>
<p>
  DUNE uses the combined-fit &sigma;<sub>x</sub>, sin&sup2;&theta;<sub>23</sub> and
  &Delta;m&sup2;<sub>31</sub>; its &delta;<sub>CP</sub> and density are assumed.
  It is a prediction, not a fit to DUNE data.
</p>

<h2>5. Figures</h2>
<p>
  Solid curves: wave packet. Dotted curves: plane wave with the <b>same</b> oscillation
  parameters (not a separate plane-wave fit).
</p>

<h3>MINOS</h3>
<p align="center"><img src="MINOS_prob_triality.png" alt="MINOS probabilities and triality terms" width="750"></p>

<h3>NOvA</h3>
<p align="center"><img src="NOvA_prob_triality.png" alt="NOvA probabilities and triality terms" width="750"></p>

<h3>DUNE</h3>
<p align="center"><img src="DUNE_prob_triality.png" alt="DUNE probabilities and triality terms" width="750"></p>

<h2>6. Energy-bin results</h2>
<p>
  Averages are uniform in energy, with no flux, cross-section or resolution weighting.
  The bins are analysis bins, not experimental reconstruction bins. WP: wave packet.
  PW: plane wave. The columns &tau; and B&sup2; include the factor 4/5.
</p>

<h3>MINOS</h3>
<table>
  <tr><th>E (GeV)</th><th>P<sub>&mu;&mu;</sub> WP</th><th>P<sub>&mu;&mu;</sub> PW</th><th>P~&sup2;</th><th>V~&sup2;</th><th>(4/5)&tau; WP</th><th>(4/5)&tau; PW</th><th>(4/5)B&sup2;</th></tr>
  <tr><td>0.461&ndash;1.0</td><td>0.604</td><td>0.673</td><td>0.248</td><td>0.018</td><td>0.198</td><td>0.495</td><td>0.536</td></tr>
  <tr><td>1.0&ndash;1.5</td><td>0.170</td><td>0.136</td><td>0.487</td><td>0.080</td><td>0.308</td><td>0.361</td><td>0.126</td></tr>
  <tr><td>1.5&ndash;2.0</td><td>0.203</td><td>0.195</td><td>0.418</td><td>0.074</td><td>0.475</td><td>0.491</td><td>0.033</td></tr>
  <tr><td>2.0&ndash;3.0</td><td>0.473</td><td>0.472</td><td>0.195</td><td>0.033</td><td>0.763</td><td>0.771</td><td>0.009</td></tr>
  <tr><td>3.0&ndash;4.0</td><td>0.696</td><td>0.697</td><td>0.319</td><td>0.011</td><td>0.668</td><td>0.670</td><td>0.002</td></tr>
  <tr><td>4.0&ndash;6.0</td><td>0.838</td><td>0.838</td><td>0.567</td><td>0.003</td><td>0.429</td><td>0.430</td><td>0.001</td></tr>
  <tr><td>6.0&ndash;9.705</td><td>0.931</td><td>0.931</td><td>0.794</td><td>0.001</td><td>0.205</td><td>0.205</td><td>0.000</td></tr>
</table>

<h3>NOvA</h3>
<table>
  <tr><th>E (GeV)</th><th>P<sub>&mu;&mu;</sub> WP</th><th>P<sub>&mu;&mu;</sub> PW</th><th>P~&sup2;</th><th>V~&sup2;</th><th>(4/5)&tau; WP</th><th>(4/5)&tau; PW</th><th>(4/5)B&sup2;</th></tr>
  <tr><td>0.872&ndash;1.25</td><td>0.439</td><td>0.393</td><td>0.201</td><td>0.030</td><td>0.108</td><td>0.629</td><td>0.661</td></tr>
  <tr><td>1.25&ndash;1.75</td><td>0.162</td><td>0.049</td><td>0.507</td><td>0.063</td><td>0.101</td><td>0.147</td><td>0.329</td></tr>
  <tr><td>1.75&ndash;2.25</td><td>0.208</td><td>0.178</td><td>0.429</td><td>0.050</td><td>0.396</td><td>0.458</td><td>0.124</td></tr>
  <tr><td>2.25&ndash;3.0</td><td>0.413</td><td>0.409</td><td>0.212</td><td>0.026</td><td>0.716</td><td>0.758</td><td>0.045</td></tr>
  <tr><td>3.0&ndash;3.75</td><td>0.601</td><td>0.602</td><td>0.227</td><td>0.012</td><td>0.745</td><td>0.761</td><td>0.017</td></tr>
  <tr><td>3.75&ndash;4.5</td><td>0.718</td><td>0.719</td><td>0.349</td><td>0.006</td><td>0.638</td><td>0.644</td><td>0.007</td></tr>
</table>

<h3>DUNE</h3>
<table>
  <tr><th>E (GeV)</th><th>P<sub>&mu;&mu;</sub> WP</th><th>P<sub>&mu;&mu;</sub> PW</th><th>P~&sup2;</th><th>V~&sup2;</th><th>(4/5)&tau; WP</th><th>(4/5)&tau; PW</th><th>(4/5)B&sup2;</th></tr>
  <tr><td>0.5&ndash;1.0</td><td>0.526</td><td>0.440</td><td>0.162</td><td>0.034</td><td>0.074</td><td>0.509</td><td>0.731</td></tr>
  <tr><td>1.0&ndash;1.5</td><td>0.675</td><td>0.876</td><td>0.291</td><td>0.015</td><td>0.106</td><td>0.316</td><td>0.588</td></tr>
  <tr><td>1.5&ndash;2.0</td><td>0.413</td><td>0.396</td><td>0.214</td><td>0.062</td><td>0.454</td><td>0.686</td><td>0.269</td></tr>
  <tr><td>2.0&ndash;3.0</td><td>0.119</td><td>0.095</td><td>0.555</td><td>0.111</td><td>0.252</td><td>0.272</td><td>0.083</td></tr>
  <tr><td>3.0&ndash;4.0</td><td>0.265</td><td>0.261</td><td>0.323</td><td>0.067</td><td>0.588</td><td>0.602</td><td>0.021</td></tr>
  <tr><td>4.0&ndash;5.0</td><td>0.469</td><td>0.469</td><td>0.179</td><td>0.032</td><td>0.781</td><td>0.789</td><td>0.008</td></tr>
  <tr><td>5.0&ndash;6.0</td><td>0.614</td><td>0.614</td><td>0.229</td><td>0.016</td><td>0.752</td><td>0.755</td><td>0.003</td></tr>
  <tr><td>6.0&ndash;8.0</td><td>0.743</td><td>0.743</td><td>0.387</td><td>0.007</td><td>0.605</td><td>0.606</td><td>0.001</td></tr>
</table>

<h3>Main observations</h3>
<ul>
  <li>Wave-packet damping mainly affects the low-energy bins, where ignorance takes over part of the weight carried by entanglement in the plane-wave case.</li>
  <li>Lowest-bin (4/5)&tau;, plane wave to wave packet: MINOS 0.495 to 0.198, NOvA 0.629 to 0.108, DUNE 0.509 to 0.074.</li>
  <li>At higher energies the two descriptions nearly coincide.</li>
  <li>A small tangle near a P<sub>&mu;&mu;</sub> minimum is not by itself a sign of decoherence, since &tau; &le; 4P<sub>&mu;&mu;</sub>(1 &minus; P<sub>&mu;&mu;</sub>).</li>
</ul>

<h2>7. Convex-roof validation</h2>
<p>
  The convex roof was minimized numerically over five-state mixtures (8 random starts,
  30 energies per experiment), without using the eigenvalue formula.
</p>
<table>
  <tr><th>Experiment</th><th>max |convex roof &minus; QFI|</th></tr>
  <tr><td>MINOS</td><td>1.526e-06</td></tr>
  <tr><td>NOvA</td><td>1.585e-06</td></tr>
  <tr><td>DUNE</td><td>5.294e-07</td></tr>
</table>
<p align="center"><img src="convex_roof_vs_qfi.png" alt="Convex roof compared with quantum Fisher information" width="850"></p>

<h2>8. Limitations and references</h2>
<ul>
  <li>No detector energy resolution in the fit or in the triality calculation</li>
  <li>Data points are digitised, and significances are Gaussian equivalents</li>
  <li>Constant matter density and no parameter uncertainties propagated to the triality terms</li>
  <li>The choice of flavor modes as subsystems, and n = 4 for (e, &tau;), are conventions</li>
</ul>
<ol>
  <li>W. Wu and J. Wang, <i>Entropy</i> <b>22</b>, 813 (2020)</li>
  <li>S. D&uuml;rr, <i>Phys. Rev. A</i> <b>64</b>, 042113 (2001)</li>
  <li>S. Yu, <a href="https://arxiv.org/abs/1302.5311">arXiv:1302.5311</a></li>
  <li>G. T&oacute;th and D. Petz, <i>Phys. Rev. A</i> <b>87</b>, 032324 (2013)</li>
  <li>Earlier version of this study: <a href="https://arxiv.org/abs/2609.02975">arXiv:2609.02975</a></li>
</ol>
