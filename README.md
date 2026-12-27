<h1 align="center">Triality Relations in Wave-Packet Neutrino Oscillations</h1>

<p align="center">
  Wave-packet fits to MINOS and NOvA data with energy smearing, mixed-state complementarity
  and the exact tangle, with predictions for DUNE
</p>

<p><b>Author:</b> Baktiar, Kirori Mal College, University of Delhi</p>

<h2>Contents</h2>
<ol>
  <li>Files and usage</li>
  <li>Theory</li>
  <li>Wave-packet width fit</li>
  <li>Triality inputs</li>
  <li>Triality figures</li>
  <li>Energy-bin results</li>
  <li>Convex-roof validation</li>
  <li>Limitations and references</li>
</ol>

<h2>1. Files and usage</h2>
<table>
  <tr><th>File</th><th>Purpose</th></tr>
  <tr><td><a href="MINOS%20and%20NOvA%20combined%20(chi%20square%20Gouvea%20paper%20formula)%20Energy%20Smearing.py"><code>MINOS and NOvA combined (chi square Gouvea paper formula) Energy Smearing.py</code></a></td><td>Fits &sigma;<sub>x</sub> to MINOS and NOvA data; writes <code>fit_results.json</code></td></tr>
  <tr><td><a href="Triality_PW_vs_WP%20(with%20energy%20reconstruction).py"><code>Triality_PW_vs_WP (with energy reconstruction).py</code></a></td><td>Probabilities, triality terms, energy bins, convex-roof check</td></tr>
  <tr><td><code>MINOS_Combined_Dataset-new.xlsx</code></td><td>MINOS data</td></tr>
  <tr><td><code>NOvA_combined (1).xlsx</code></td><td>NOvA data</td></tr>
  <tr><td><code>chi2_profiles_smeared.png</code>, <code>data_vs_model_smeared.png</code></td><td>Figures from the fit script</td></tr>
  <tr><td><code>MINOS_triality_smeared.png</code>, <code>NOvA_triality_smeared.png</code>, <code>DUNE_triality_smeared.png</code>, <code>convex_roof_vs_qfi.png</code></td><td>Figures from the triality script</td></tr>
  <tr><td><code>LICENSE</code></td><td>License terms</td></tr>
</table>

<p>Run the fit first, because the triality script reads its output, <code>fit_results.json</code>.</p>

<pre><code>pip install numpy scipy matplotlib pandas openpyxl
python "MINOS and NOvA combined (chi square Gouvea paper formula) Energy Smearing.py"
python "Triality_PW_vs_WP (with energy reconstruction).py"</code></pre>

<p>
  Before running, set <code>MINOS_FILE</code> and <code>NOVA_FILE</code> in the fit script to the
  two <code>.xlsx</code> files in this repository. Close each plot window to continue.
</p>

<h2>2. Theory</h2>

<h3>2.1 State</h3>
<p>
  A &nu;<sub>&mu;</sub> wave packet is propagated through constant-density matter. With matter
  eigenvalues &lambda;<sub>j</sub> and eigenvectors W,
</p>
<pre><code>F_ab = sum_jk W_aj W*_mj W*_bk W_mk exp[-i(lam_j - lam_k)L] exp(-D_jk)
D_jk = [ (lam_j - lam_k) L / (2 sqrt2 E sigma_x) ]^2</code></pre>
<p>
  Here m denotes the muon flavor and P(&nu;<sub>&mu;</sub>&rarr;&nu;<sub>&beta;</sub>) =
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
  independent physics test. For a plane wave at fixed true energy the state is pure and B = 0.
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

<h3>2.4 Energy reconstruction</h3>
<p>
  Probabilities and triality terms are computed at true energy, then averaged with a Gaussian
  response of width &sigma;<sub>E</sub> = r E and a flat flux, with r = 0.15 (MINOS),
  0.08 (NOvA) and 0.14 (DUNE). These resolutions are assumed. The average of a nonlinear
  quantity such as &tau; or B&sup2; differs from its value on the energy-averaged state.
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
  <tr><td>Best-fit &sigma;<sub>x</sub> (m)</td><td>8.69e-16</td><td>2.81e-16</td><td>3.73e-16</td></tr>
  <tr><td>sin&sup2;&theta;<sub>23</sub></td><td>0.618</td><td>0.571</td><td>0.630</td></tr>
  <tr><td>&Delta;m&sup2;<sub>31</sub> (eV&sup2;)</td><td>2.318e-3</td><td>2.346e-3</td><td>2.398e-3</td></tr>
  <tr><td>&Delta;&chi;&sup2; of plane wave (read from profile)</td><td>&asymp; 1.7</td><td>&asymp; 2.0</td><td>&asymp; 2.67</td></tr>
  <tr><td>90% CL: lowest allowed grid point (m)</td><td>2.81e-16</td><td>2.81e-16</td><td>2.81e-16</td></tr>
  <tr><td>90% CL: upper limit</td><td>none</td><td>none</td><td>none</td></tr>
</table>
<p>
  <b>The plane wave is not excluded at 90% CL by any of the three fits.</b> The combined result
  is marginal, just below the 2.71 threshold.
</p>
<p align="center"><img src="chi2_profiles_smeared.png" alt="Delta chi-square profiles versus sigma_x" width="750"></p>
<p align="center"><img src="data_vs_model_smeared.png" alt="MINOS and NOvA data with plane-wave and wave-packet fits" width="900"></p>
<p>In this data comparison, the plane-wave curve has its own best-fit oscillation parameters.</p>

<h2>4. Triality inputs</h2>
<table>
  <tr><th></th><th>MINOS</th><th>NOvA</th><th>DUNE</th></tr>
  <tr><td>L (km)</td><td>735</td><td>810</td><td>1300</td></tr>
  <tr><td>Density (g/cm&sup3;)</td><td>2.6</td><td>2.85</td><td>2.848</td></tr>
  <tr><td>&sigma;<sub>x</sub> (m)</td><td>8.69e-16</td><td>2.81e-16</td><td>3.73e-16</td></tr>
  <tr><td>sin&sup2;&theta;<sub>12</sub></td><td>sin&sup2;(33.82&deg;)</td><td>0.307</td><td>0.307</td></tr>
  <tr><td>sin&sup2;&theta;<sub>13</sub></td><td>sin&sup2;(8.61&deg;)</td><td>0.0210</td><td>0.0210</td></tr>
  <tr><td>sin&sup2;&theta;<sub>23</sub></td><td>0.618</td><td>0.571</td><td>0.630</td></tr>
  <tr><td>&Delta;m&sup2;<sub>21</sub> (eV&sup2;)</td><td>7.39e-5</td><td>7.53e-5</td><td>7.53e-5</td></tr>
  <tr><td>&Delta;m&sup2;<sub>31</sub> (eV&sup2;)</td><td>2.318e-3</td><td>2.346e-3</td><td>2.398e-3</td></tr>
  <tr><td>&delta;<sub>CP</sub></td><td>2&pi;</td><td>0.82&pi;</td><td>&minus;0.5&pi;</td></tr>
  <tr><td>r = &sigma;<sub>E</sub>/E</td><td>0.15</td><td>0.08</td><td>0.14</td></tr>
</table>
<p>
  DUNE uses the combined-fit &sigma;<sub>x</sub>, sin&sup2;&theta;<sub>23</sub> and
  &Delta;m&sup2;<sub>31</sub>; its &delta;<sub>CP</sub>, density and resolution are assumed.
  It is a prediction, not a fit to DUNE data.
</p>

<h2>5. Triality figures</h2>
<p>
  Solid curves: wave packet. Dotted curves: plane wave with the <b>same</b> oscillation
  parameters (not a separate plane-wave fit).
</p>

<h3>MINOS</h3>
<p align="center"><img src="MINOS_triality_smeared.png" alt="MINOS probabilities and triality terms" width="750"></p>

<h3>NOvA</h3>
<p align="center"><img src="NOvA_triality_smeared.png" alt="NOvA probabilities and triality terms" width="750"></p>

<h3>DUNE</h3>
<p align="center"><img src="DUNE_triality_smeared.png" alt="DUNE probabilities and triality terms" width="750"></p>

<h2>6. Energy-bin results</h2>
<p>
  Averages over reconstructed-energy bins with the Gaussian response and a flat flux (no
  cross-section weighting). WP: wave packet. PW: plane wave with the same oscillation
  parameters. The columns &tau; and B&sup2; include the factor 4/5. The bin-averaged
  plane-wave B&sup2; is zero and is not listed.
</p>

<h3>MINOS</h3>
<table>
  <tr><th>E (GeV)</th><th>P<sub>&mu;&mu;</sub> WP</th><th>P<sub>&mu;&mu;</sub> PW</th><th>P~&sup2; WP</th><th>P~&sup2; PW</th><th>V~&sup2; WP</th><th>V~&sup2; PW</th><th>(4/5)&tau; WP</th><th>(4/5)&tau; PW</th><th>(4/5)B&sup2; WP</th></tr>
  <tr><td>0.461&ndash;1.0</td><td>0.571</td><td>0.607</td><td>0.322</td><td>0.521</td><td>0.023</td><td>0.026</td><td>0.234</td><td>0.453</td><td>0.421</td></tr>
  <tr><td>1.0&ndash;1.5</td><td>0.158</td><td>0.142</td><td>0.554</td><td>0.592</td><td>0.075</td><td>0.078</td><td>0.291</td><td>0.330</td><td>0.080</td></tr>
  <tr><td>1.5&ndash;2.0</td><td>0.207</td><td>0.202</td><td>0.457</td><td>0.470</td><td>0.067</td><td>0.068</td><td>0.454</td><td>0.462</td><td>0.021</td></tr>
  <tr><td>2.0&ndash;3.0</td><td>0.472</td><td>0.471</td><td>0.240</td><td>0.241</td><td>0.031</td><td>0.031</td><td>0.723</td><td>0.727</td><td>0.005</td></tr>
  <tr><td>3.0&ndash;4.0</td><td>0.694</td><td>0.694</td><td>0.337</td><td>0.337</td><td>0.011</td><td>0.011</td><td>0.651</td><td>0.652</td><td>0.001</td></tr>
  <tr><td>4.0&ndash;6.0</td><td>0.836</td><td>0.836</td><td>0.570</td><td>0.570</td><td>0.003</td><td>0.003</td><td>0.427</td><td>0.427</td><td>0.000</td></tr>
  <tr><td>6.0&ndash;9.705</td><td>0.930</td><td>0.930</td><td>0.793</td><td>0.793</td><td>0.001</td><td>0.001</td><td>0.206</td><td>0.206</td><td>0.000</td></tr>
</table>

<h3>NOvA</h3>
<table>
  <tr><th>E (GeV)</th><th>P<sub>&mu;&mu;</sub> WP</th><th>P<sub>&mu;&mu;</sub> PW</th><th>P~&sup2; WP</th><th>P~&sup2; PW</th><th>V~&sup2; WP</th><th>V~&sup2; PW</th><th>(4/5)&tau; WP</th><th>(4/5)&tau; PW</th><th>(4/5)B&sup2; WP</th></tr>
  <tr><td>0.872&ndash;1.25</td><td>0.419</td><td>0.386</td><td>0.223</td><td>0.387</td><td>0.030</td><td>0.046</td><td>0.090</td><td>0.567</td><td>0.657</td></tr>
  <tr><td>1.25&ndash;1.75</td><td>0.161</td><td>0.050</td><td>0.519</td><td>0.781</td><td>0.059</td><td>0.074</td><td>0.090</td><td>0.145</td><td>0.331</td></tr>
  <tr><td>1.75&ndash;2.25</td><td>0.205</td><td>0.174</td><td>0.445</td><td>0.513</td><td>0.048</td><td>0.051</td><td>0.380</td><td>0.436</td><td>0.128</td></tr>
  <tr><td>2.25&ndash;3.0</td><td>0.408</td><td>0.404</td><td>0.229</td><td>0.235</td><td>0.025</td><td>0.025</td><td>0.699</td><td>0.740</td><td>0.047</td></tr>
  <tr><td>3.0&ndash;3.75</td><td>0.596</td><td>0.597</td><td>0.233</td><td>0.234</td><td>0.011</td><td>0.011</td><td>0.738</td><td>0.755</td><td>0.017</td></tr>
  <tr><td>3.75&ndash;4.5</td><td>0.714</td><td>0.715</td><td>0.349</td><td>0.350</td><td>0.006</td><td>0.006</td><td>0.638</td><td>0.645</td><td>0.008</td></tr>
</table>

<h3>DUNE</h3>
<table>
  <tr><th>E (GeV)</th><th>P<sub>&mu;&mu;</sub> WP</th><th>P<sub>&mu;&mu;</sub> PW</th><th>P~&sup2; WP</th><th>P~&sup2; PW</th><th>V~&sup2; WP</th><th>V~&sup2; PW</th><th>(4/5)&tau; WP</th><th>(4/5)&tau; PW</th><th>(4/5)B&sup2; WP</th></tr>
  <tr><td>0.5&ndash;1.0</td><td>0.530</td><td>0.475</td><td>0.169</td><td>0.477</td><td>0.032</td><td>0.060</td><td>0.065</td><td>0.463</td><td>0.734</td></tr>
  <tr><td>1.0&ndash;1.5</td><td>0.621</td><td>0.758</td><td>0.265</td><td>0.580</td><td>0.023</td><td>0.018</td><td>0.153</td><td>0.401</td><td>0.560</td></tr>
  <tr><td>1.5&ndash;2.0</td><td>0.384</td><td>0.387</td><td>0.307</td><td>0.384</td><td>0.067</td><td>0.073</td><td>0.358</td><td>0.543</td><td>0.268</td></tr>
  <tr><td>2.0&ndash;3.0</td><td>0.145</td><td>0.123</td><td>0.525</td><td>0.575</td><td>0.102</td><td>0.107</td><td>0.287</td><td>0.318</td><td>0.086</td></tr>
  <tr><td>3.0&ndash;4.0</td><td>0.279</td><td>0.274</td><td>0.345</td><td>0.355</td><td>0.065</td><td>0.066</td><td>0.568</td><td>0.580</td><td>0.023</td></tr>
  <tr><td>4.0&ndash;5.0</td><td>0.474</td><td>0.473</td><td>0.216</td><td>0.217</td><td>0.032</td><td>0.032</td><td>0.743</td><td>0.750</td><td>0.008</td></tr>
  <tr><td>5.0&ndash;6.0</td><td>0.615</td><td>0.615</td><td>0.255</td><td>0.255</td><td>0.017</td><td>0.017</td><td>0.724</td><td>0.728</td><td>0.004</td></tr>
  <tr><td>6.0&ndash;8.0</td><td>0.743</td><td>0.743</td><td>0.400</td><td>0.400</td><td>0.007</td><td>0.007</td><td>0.592</td><td>0.593</td><td>0.001</td></tr>
</table>

<h3>Main observations</h3>
<ul>
  <li>Wave-packet damping mainly affects the low-energy bins; at high energy the two descriptions nearly coincide.</li>
  <li>Lowest-bin (4/5)&tau;, plane wave to wave packet: MINOS 0.453 to 0.234, NOvA 0.567 to 0.090, DUNE 0.463 to 0.065.</li>
  <li>The bin-averaged (4/5)&tau; (wave packet) peaks at 0.723 (MINOS, 2&ndash;3 GeV), 0.738 (NOvA, 3&ndash;3.75 GeV) and 0.743 (DUNE, 4&ndash;5 GeV).</li>
  <li>A small tangle near a P<sub>&mu;&mu;</sub> minimum is not by itself a sign of decoherence, since &tau; &le; 4P<sub>&mu;&mu;</sub>(1 &minus; P<sub>&mu;&mu;</sub>).</li>
</ul>

<h2>7. Convex-roof validation</h2>
<p>
  The convex roof was minimised numerically over five-state mixtures (8 random starts,
  30 energies per experiment), without using the eigenvalue formula. The check uses true
  energy, because the identity is a statement about the state itself.
</p>
<table>
  <tr><th>Experiment</th><th>max |convex roof &minus; QFI|</th></tr>
  <tr><td>MINOS</td><td>2.34e-05</td></tr>
  <tr><td>NOvA</td><td>9.13e-07</td></tr>
  <tr><td>DUNE</td><td>3.45e-06</td></tr>
</table>
<p align="center"><img src="convex_roof_vs_qfi.png" alt="Convex roof compared with quantum Fisher information" width="850"></p>

<h2>8. Limitations and references</h2>
<ul>
  <li>Energy resolutions are assumed and the flux is taken as flat</li>
  <li>Data points are digitised, and significances are Gaussian equivalents not calibrated with pseudo-experiments</li>
  <li>The 90% CL lower bounds are limited by the &sigma;<sub>x</sub> grid spacing; the NOvA best fit sits at the lowest allowed point and is not resolved</li>
</ul>
<ol>
  <li>W. Wu and J. Wang, <i>Entropy</i> <b>22</b>, 813 (2020)</li>
  <li>S. D&uuml;rr, <i>Phys. Rev. A</i> <b>64</b>, 042113 (2001)</li>
  <li>S. Yu, <a href="https://arxiv.org/abs/1302.5311">arXiv:1302.5311</a></li>
  <li>G. T&oacute;th and D. Petz, <i>Phys. Rev. A</i> <b>87</b>, 032324 (2013)</li>
  <li>Earlier version of this study: <a href="https://arxiv.org/abs/2609.02975">arXiv:2609.02975</a></li>
</ol>
