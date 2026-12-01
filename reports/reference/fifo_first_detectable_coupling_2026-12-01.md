# Messbare Einzelspur, unveraenderter Grobtransport

Stand: 2026-12-01. Anschluss an den
[offenen Raum bei festem Gain](fifo_open_space_slow_forgetting_2026-12-01.md).
Analytische Skalierung bestehender Parameter, kein neuer Kernel,
kein zweiter Schreiber und keine Zieltrajektorie.

## Ein konkreter Unterschied zwischen Messwirkung und Bewegung

Sei $d\ge3$, $\varepsilon>0$ und $M_0>0$ fest, der Speicher
anfangs leer, $q=1-\alpha$, und $H_\alpha\to\infty$ ohne
Rate (einschliesslich untrunkierter Zeitgewichtung). Die
endliche gerade Gaussmischung $K$ sei nichttrivial und ihre
Breiten und Amplituden bleiben fest. Beobachtet werden
$N=\lfloor T/\alpha\rfloor$ Updates auf der Vergessensskala.
Die vorige Ganzpfadschranke zeigt: Fuer
$|\eta_\alpha|\sqrt\alpha\to0$ verschwindet jeder Unterschied
zur freien Bahn in Totalvariation.

Setze nun $\eta_\alpha=\beta/\sqrt\alpha$ mit festem $\beta\ne0$.
**Die volle Folge der Schreiborte und die freie Bahn werden
statistisch unterscheidbar. Dennoch bleibt die diffusiv
skalierte Bahngrenze dieselbe Brownsche Bewegung
$\varepsilon W$ wie bei Gain null.** Die native Spur konvergiert,
falls $\alpha H_\alpha\to h\in[0,\infty]$, gemeinsam mit dem Kopf
zur selben altersgewichteten Brownschen Ortsverteilung wie
im Referenzfall. Es entsteht keine grobe Bindung oder neue
Transportmode. Dies ist die erste nachweisbare **Pfadskala**
in $\eta_\alpha$, keine Schwelle fuer Paarbildung.

## Die Beweiskette

Unter dem freien Gesetz schreibe $v_i=\varepsilon\xi_i$,
$f=\nabla K$ und

$$
a_n^\alpha
 =\sum_{k=1}^{\min(H_\alpha-1,n-1)} q^k f(S_n-S_{n-k}).
$$

Das ist exakt der native Driftfaktor, ohne $M_0\alpha$ und
Gain; bei leerem Start fehlt $X_0$ als Quellmarke. Der
Altersnullterm ist kraftlos. Ergaenze nur fuer den Beweis
die freien Inkremente zu einer zweiseitigen iid-Folge.
Die stationaere Referenz fuer den Driftfaktor ist
$a_n^*=\sum_{k\ge1} f(S_n-S_{n-k})$.
Die [Besuchsschranke](fifo_open_space_slow_forgetting_2026-12-01.md#selbstkonsistente-spur-freier-kopf-auf-der-vergessensskala)
macht die Summe der Absolutbetraege in $L^2$ endlich:
Fuer Alter $k>L$ kostet ihr Quadrat hoechstens
$\|f\|_\infty A_{>L}+2A_{>L}A_{>0}$ mit
$A_{>L}=\sum_{k>L}\sup_x E_x|f(S_k)|\to0$.
Fuer $n>L$ und $H_\alpha>L$ sind die weggelassenen
oder abweichend gewichteten Beitraege daher uniform
klein in $L^2$, indem man zuerst $L$ gross waehlt,
dann $q^k\to1$ auf den endlich vielen jungen Altern nutzt.
Die endliche Startphase traegt im Mittel nichts bei.

Der zweiseitige Driftfaktor ist eine ergodische Funktion
der iid-Inkremente. Spiegelsymmetrie gibt $E_0a_n^*=0$.
Setze $\kappa=E_0|a_n^*|^2<\infty$. Dieser Wert ist
strikt positiv: Bedingt auf das juengste Inkrement $u$
hat die Summe Mittelwert $g(u)=\sum_{j\ge0}P_0^j f(u)$
mit der freien Gaussfaltung $P_0$.
Die Reihe konvergiert gleichmaessig dank der
$j^{-d/2}$-Dichteschranke. Waere $g$ identisch null,
wuerde $(I-P_0)g=f$ auch $f=0$ erzwingen. Stetigkeit
und voller Gauss-Traeger ergeben $\kappa\ge E|g(u)|^2>0$.

Ergodensatz und die $L^2$-Annaeherung geben, gleichmaessig
auf kompakten Zeitintervallen in Wahrscheinlichkeit, mit
$N_t=\lfloor t/\alpha\rfloor$,

$$
\alpha\sum_{0\le n<N_t}a_n^\alpha\longrightarrow 0,
\qquad
\alpha\sum_{0\le n<N_t}|a_n^\alpha|^2\longrightarrow\kappa t.
$$

Fuer die Gleichmaessigkeit genuegen die
gleichmaessigen partiellen Summen aus dem Ergodensatz und
die aufsummierte $L^1$-Abweichung; fuer die Quadrate
folgt diese aus Cauchy--Schwarz. Der freie Skalenkopf
$W_\alpha=\sqrt\alpha\sum\xi_{n+1}$ und die aus den
Schritten ablesbare Statistik
$M_\alpha=\sqrt\alpha\sum a_n^\alpha\cdot\xi_{n+1}$
sind gemeinsam ein Martingal unter der Nullregel.
Ihre vorhersagbare Kreuzkovariation ist die erste Summe
oben; die Varianz von $M_\alpha$ ist die zweite.
Lindeberg folgt, weil die Spruenge vor dem Faktor
$\sqrt\alpha$ durch $(1+\sum_{k\ge1}|f(S_n-S_{n-k})|)
|\xi_{n+1}|$ mit einer festen $L^2$-Huelle dominiert sind.
Der [Martingal-FCLT](https://arxiv.org/abs/0712.1929)
liefert $(W_\alpha,M_\alpha)\Rightarrow(W,\sqrt\kappa B)$
mit **unabhaengigen** Standard-Brownschen Bewegungen
der Dimensionen $d$ und eins.

Die native bedingte Gaussdrift ist
$-\beta M_0\sqrt\alpha\,a_n^\alpha$. Mit
$\theta=\beta M_0/\varepsilon$ ist der Logarithmus
des Dichteverhaeltnisses zum freien Pfad exakt

$$
\log L_\alpha(T)
=-\theta M_\alpha(T)
-\tfrac12\theta^2\alpha\sum_{n<N}|a_n^\alpha|^2.
$$

Die ablesbare Statistik verwendet jeweils den beobachteten
Schritt geteilt durch $\varepsilon$, keine unter der
Alternativregel unbekannte Innovation. Das Grenzgewicht
$\exp(-\theta\sqrt\kappa B_T-\theta^2\kappa T/2)$
hat Erwartung eins, genau wie jedes $L_\alpha(T)$.
Nichtnegativitaet, Verteilungskonvergenz und Konvergenz
der ersten Momente liefern gleichmaessige Integrierbarkeit.
Gewichten mit $L_\alpha(T)$ uebertraegt so die Konvergenz
unter die Alternativregel. Es verschiebt $M_\alpha(T)$
von einem zentrierten Gaussgesetz zum Mittelwert
$-\theta\kappa T$ bei gleicher Varianz $\kappa T$.
Die unabhaengige grobe Kopfbewegung bleibt dagegen
unveraendert. Dasselbe Gewicht aendert auch nicht
den gemeinsamen Grenzwert mit der aus ihr gewonnenen
Riemannsumme der Spur. Das ist die direkte Likelihood-
Gewichtung im Sinn von Le Cams drittem Lemma.

## Eine quantitative Vorhersage statt eines Parameterscans

Die Totalvariation der **vollen** Kopfpfade konvergiert
wegen derselben Integrierbarkeit gegen
$\tfrac12 E|\exp(-\theta\sqrt\kappa B_T-\theta^2\kappa T/2)-1|$,
also

$$
2\Phi\!\left(\frac{|\beta|M_0\sqrt{\kappa T}}{2\varepsilon}\right)-1.
$$

Dieser Wert liegt fuer endliches $T>0$ strikt zwischen
null und eins. $\Phi$ bezeichnet hier die Standardgauss-
Verteilungsfunktion. Fuer eine Gaussmischung laesst sich
$\kappa$ aus freien, nicht aus nachjustierten Bahnen
bestimmen. Es ist die absolut summierbare Doppelreihe
$\sum_{i,j\ge1}E[f(S_i)\cdot f(S_j)]$.
Fuer zwei Gausskomponenten mit Amplituden $A_a,A_b$
und Breiten $\sigma_a,\sigma_b$ ist der Beitrag
des Indexpaares $(i,j)$

$$
\frac{A_a A_b}{\sigma_a^2\sigma_b^2}
\frac{d\varepsilon^2\min(i,j)}
{\det(I+C_{ij}D_{ab})^{d/2+1}},
\qquad
C_{ij}=\varepsilon^2
\begin{pmatrix}i&\min(i,j)\\\min(i,j)&j\end{pmatrix},
\quad D_{ab}=\operatorname{diag}(\sigma_a^{-2},\sigma_b^{-2}).
$$

Die Formel folgt durch eine quadratische Gaussgewichtung;
sie gilt bei $i=j$ durch Stetigkeit. Der Reihenrest, wenn
man $i,j\le L$ behaelt, ist $O(L^{1-d/2})$: Fuer $i<j$
mit $j>L$ ist entweder $i>L/2$ oder $j-i>L/2$;
die Besuchsschranke faktorisiert nach Konditionieren bei $i$.
Die [festen Kontrollen](../../tests/test_fifo_first_detectable_coupling.py)
pruefen den Likelihood-Faktor am nativen Einzelschritt und
die gemischten Gaussmomente durch Quadratur, ohne Zielpfad.

Bei [Cannizzaro und Giles](https://doi.org/10.1007/s00440-025-01363-y)
veraendert eine andere schwache Kopplung im kontinuierlichen
2D-Polymermodell sogar den Diffusionskoeffizienten. Das ist
kein Gegenbeispiel: Hier sind diskrete 3D-oder-hoehere
FIFO-Spur, feste Kernelbreite und Pfad-Nachweisgrenze
geprueft. In unserer Skalierung ist ein positiver
Schrittfolgen-Test **kein** Grund, eine Paarbildung oder
eine Fernkraft zu behaupten. Staerkere oder anders
skalierte Kopplungen bleiben offen und sind nicht freigegeben.
