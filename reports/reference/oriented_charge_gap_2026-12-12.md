# Groessenstabilisierung bindet keine Rotationsladung ohne Spektralluecke

Stand: 2026-12-12. Analytische Grenzpruefung, keine neue Grunddynamik.
Der [Umlauf-Readout](oriented_memory_loop_readout_2026-12-12.md) hat die
Geometrie mit der richtigen Skalierung gegen Schrumpfen. Selbst wenn
sie einen positiven Energiebeitrag erhalten wuerde, folgt daraus keine
Bindung einer getrennt erhaltenen Rotationsladung.

**Ergebnis.** Ein lokales Energieminimum bei fester Rotationsladung ist
ausgeschlossen, wenn seine Drehfrequenz ueber der niedrigsten Frequenz
ladungstragender Fernfeldmoden liegt. Im lueckenlosen Richtungsmodell
gilt dieser Ausschluss fuer jede von null verschiedene Drehfrequenz,
auch bei einem stabilisierenden Verwindungsterm. Anders als die
[fruehere globale Energieprobe](gaussian_vector_knot_scale_2026-12-12.md)
braucht der Beweis keinen Ersatz des ganzen Knotens: Eine beliebig kleine
Stoerung weit vom Kern entfernt genuegt.

## Festhalten der Gesamtladung

Betrachte ein glattes Richtungsfeld $n:\mathbb R^3\to S^2$ mit
$n\to e_3$, $\nabla n\to0$ und $n-e_3\in L^2$. Sei $E_J[n]$ der
vorige Gauss-Austausch mit nichtnegativem Fourier-Symbol $D(k)$ und
$D(k)\le C|k|^2$. In der folgenden Rechnung darf ein positiver raeumlicher
Verwindungsterm $\kappa E_4[n]$ hinzukommen, mit
$E_4[n]=\frac12\int\sum_{i<j}|n\cdot(\partial_i n\times\partial_j n)|^2\,dx$.
Zum Vergleich parametrisiert $\mu\ge0$ einen moeglichen Transversalterm
$\mu^2 I[n]/2$, wobei $I[n]=\int|e_3\times n|^2\,dx$ ist. Er wird
nicht als Bestandteil der Memory-Regel angenommen; $\mu=0$ ist der
lueckenlose Fall. Die lokale kinetische Energie sei
$\frac12\int|\pi|^2\,dx$ mit $\pi\perp n$, die zu erhaltende Ladung
$Q=\int\pi\cdot(e_3\times n)\,dx$.

Bei gegebenem $n$ und $I[n]>0$ liefert Cauchy--Schwarz exakt die
minimale kinetische Energie $Q^2/(2I[n])$, erreicht durch
$\pi=(Q/I[n])e_3\times n$. Das zu minimierende Funktional ist also

$$
E_Q[n]=E_J[n]+\kappa E_4[n]+\tfrac12\mu^2 I[n]+\frac{Q^2}{2I[n]},
\qquad \omega=Q/I[n].
$$

## Eine schwache Welle weit ausserhalb des Kerns

Rotiere $n(x)$ um $e_2$ um den kleinen Winkel
$\epsilon f_R(x-b)$, wobei $f_R(x)=R^{-3/2}f(x/R)$ fuer ein festes
glattes kompaktes $f\not\equiv0$. Diese lokale Variation aendert die
Hopf-Klasse nicht. Fuer jeden $\epsilon$ waehle den obigen minimalen
Impuls zur selben Gesamtladung. Fuer festes $R$ und $|b|\to\infty$
konvergiert die zweite Variation bei $\epsilon=0$ gegen

$$
\langle f_R,D f_R\rangle+(\mu^2-\omega^2)\|f_R\|_2^2.
$$

Hier bezeichnet $D$ auch den Fourier-Multiplikator. Beim Austausch
konvergiert die erste Feldvariation nach Ruecktranslation gegen
$f_R e_1$. Der Kreuzterm der zweiten Feldvariation mit $D(n-e_3)$
verschwindet, weil die Stoerung in dessen $L^2$-Tail liegt.
Der raeumliche Verwindungsterm hat am homogenen Rand keine
quadratische Variation. Fuer das Traegheitsintegral gilt
$I'\to0$ und $I''\to2\|f_R\|_2^2$; deshalb tritt im kinetischen
Beitrag das Minuszeichen vor $\omega^2$ auf. Alle Grenzwerte gelten
fuer festes Paketprofil, bevor seine Breite veraendert wird.

Weil $\langle f_R,D f_R\rangle\le C R^{-2}\|\nabla f\|_2^2$,
ist die Variation fuer $|\omega|>\mu$ strikt negativ: Zuerst waehle
$R$ hinreichend gross, dann verschiebe das Paket hinreichend weit.
An einem kritischen Punkt ist damit eine beliebig kleine,
energieabsenkende Stoerung bei gleicher Ladung und Topologie vorhanden.
Der Beweis schliesst ein lokales Energieminimum aus, nicht jede
dynamisch langlebige Bewegung oder einen bestimmten Zerfallsweg.

## Was eine Memory-Regel tatsaechlich zeigen muesste

Die Fernfeldmoden dieses Vergleichs haben
$\Omega(k)=\sqrt{\mu^2+D(k)}$, also Unterkante $\mu$. Im linearen
Fernfeld gilt $E_2\ge\mu|Q_2|$ durch Cauchy--Schwarz fuer die
Transversalmoden und ihre Impulse. Ein breites, nahezu monochromatisches
Paket mit kreisfoermiger Polarisation kann sich dieser Energie pro
Ladung beliebig naehern. Die Bedingung $|\omega|\le\mu$ ist notwendig,
nicht hinreichend; den Schwellenfall entscheidet das Argument nicht. Die
[isospinnenden Hopf-Referenzen von Battye und Haberichter](https://arxiv.org/abs/1301.6803)
verwenden ebenfalls einen gesetzten Massenterm und pruefen ein
anderes vollstaendiges dynamisches Modell (Abschnitt II).

Fuer einen neuen Kandidaten sollten Rotationsfrequenz am isolierten
Traeger und Unterkante der **ladungstragenden** Moden aus derselben
Regel bestimmt werden. Neutrale Moden duerfen weiterhin lueckenlos
sein. Ein langreichweitiger neutraler Kanal waere damit nicht widerlegt,
aber auch nicht nachgewiesen. Weder der Massenterm noch eine solche
Trennung der Kanaele ist bisher aus dem Memory abgeleitet.
