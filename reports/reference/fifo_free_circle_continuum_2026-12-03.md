# Eine stabile freie Kreisbahn im skalaren Memory-Grenzwert

Stand: 2026-12-03. Konstruktiver Gegenfall zum
[Grossbox-Befund bei festem Rauschen](fifo_large_box_delocalization_2026-12-03.md).
Hier gilt die **rauschfreie** kontinuierliche Skalierung
$\eta=g\alpha$, $t=n\alpha$ der
[endlichen Rueckwirkung](fifo_finite_feedback_collapse_2026-12-01.md).
Weder Ring noch Falle sind vorgegeben. Analytisch
konstruierte Parameterfamilie, keine Zielbahn.

## Ein Kreis ohne geometrische Schiene

Die Regel in $\mathbb R^3$ ist
$\dot x=-g\nabla(K*\mu)(x)$ und
$\dot\mu=\delta_x-\mu$. Waehle feste Breiten
$0<s_r<s_a$ der beiden Gausskomponenten.
Normiere die repulsive Kruemmungsstaerke auf eins,
setze $\ell_r=s_r^{-2}$, $\ell_a=s_a^{-2}$ und
$\Delta=\ell_r-\ell_a>0$. Der radiale Kraftfaktor
in $\nabla K(d)=\varphi(|d|)d$ ist
$\varphi(d)=-e^{-\ell_r d^2/2}+b e^{-\ell_a d^2/2}$.

Fuer einen festen Radius $R>0$ und eine kleine
positive Winkelgeschwindigkeit $\omega$ setze
$C_s=1-\cos(\omega s)$ und

$$
A_\ell=\int_0^\infty e^{-s}C_s e^{-\ell R^2 C_s}\,ds,
\qquad
B_\ell=\int_0^\infty e^{-s}\frac{\sin(\omega s)}{\omega}
                             e^{-\ell R^2 C_s}\,ds .
$$

Die radialen und tangentialen Gleichungen sind
exakt erfuellt bei $b=A_{\ell_r}/A_{\ell_a}$ und
$1/g=B_{\ell_r}-b B_{\ell_a}$.
Fuer kleines $\omega$ ist $1/g\sim3\Delta R^2\omega^2>0$.
Die Loesung ist $x(t)=R(\cos\omega t,\sin\omega t,0)$
mit der vorbereiteten Spur
$\mu_t=\int_0^\infty e^{-s}\delta_{x(t-s)}\,ds$.
Sie schreibt ihre Spur fort und bewegt sich allein
durch deren Kraft. Kreise und Breiten werden hier
zur Konstruktion gewaehlt; es wird kein archivierter
instabiler Anker umgedeutet.

## Das volle lineare Spektrum um den Kreis

Im mitrotierenden Rahmen sei
$d_s=R(1-\cos\omega s,\sin\omega s,0)$,
$H_s=D^2 K(d_s)$, und $J$ die ebene
Rotationsmatrix mit $J e_1=e_2$.
Mit $Q(-\omega s)=e^{-\omega sJ}$ lautet der
planare Exponentenblock

$$
D_p(\lambda)=\lambda I+\omega J+
g\int_0^\infty e^{-s}H_s^{\rm plane}
         [I-Q(-\omega s)e^{-\lambda s}]\,ds .
$$

Normal zur Ebene ist er skalar:

$$
D_n(\lambda)=\lambda+
g\int_0^\infty e^{-s}\varphi(|d_s|)
                          (1-e^{-\lambda s})\,ds .
$$

In der langsamen Kreisfamilie konvergiert
$g\varphi(|d_s|)$ zu $P(s)=(s^2-12)/6$.
Der tangentiale Hessian-Eintrag geht gegen
$Q_0(s)=s^2/2-2$, die Mischterme verschwinden.
Der Grenzblock ist normal $F_P$, planar
$\operatorname{diag}(F_P,F_{Q_0})$, mit

$$
F_P(\lambda)=\frac{\lambda^3(4+3\lambda)}{3(1+\lambda)^3},
\qquad
F_{Q_0}(\lambda)=
\frac{\lambda(\lambda^3+2\lambda^2+2\lambda+2)}
     {(1+\lambda)^3}.
$$

Der kubische Faktor hat nach Routh--Hurwitz
nur strikt negative Realteile. Auf einer
festen Halbebene $\Re\lambda\ge-c$ mit
hinreichend kleinem $c>0$ kommen daher nur
Nullstellen nahe dem Ursprung infrage.
Das Integral konvergiert dort uniform, da
$gH_s$ durch ein festes Polynom in $s$
dominiert ist; grosse $|\lambda|$ sind
wegen des linearen Hauptterms invertierbar.
Zaehlen der verbleibenden Nullstellen
mit dem Argumentprinzip gibt normal drei,
planar vier. Aus Translation und Rotation
sind in **jedem** Block $0,\pm i\omega$
bereits exakt bekannt. Normal gibt es
keine weitere schwache Mode. Planar gibt es
genau eine weitere reelle Nullstelle $\lambda_R$.

## Vorzeichen der Radiusmode

Die fuehrenden Terme der planaren
Determinantenableitung heben sich auf.
Fuer das noetige naechste Vorzeichen
schreibe $u=R^2$, $w=\omega^2$, $v=uw$ und
$G=1/g$. Expansion der Integrale bei festem
$u$ ergibt

$$
\begin{aligned}
b={}&1-6\Delta v+24\Delta v w
           +\Delta(45\ell_r+9\ell_a)v^2+O(w^3),\\
G={}&3\Delta v-15\Delta v w
           -\Delta(30\ell_r+12\ell_a)v^2+O(w^3).
\end{aligned}
$$

Die Entwicklungsreste sind in $u,w$
entsprechend einmal differenzierbar;
die exponentielle Altersdichte kontrolliert
alle benoetigten Momente. Daher ist
$\det \partial_{v,w}(b,G)=18\Delta^2 v+O(w^2)$
bei festem positivem $R$, und der Wechsel
zu $(R,\omega)$ hat Determinante $4R\omega^3$.

Sei $\mathcal F$ das radiale/tangentiale
Kreisresiduum bei **festgehaltenen** Modellparametern:
$(g R[-A_{\ell_r}+bA_{\ell_a}],
R\omega[1-g(B_{\ell_r}-bB_{\ell_a})])$.
Dann sind $D_p(0)e_1=\partial_R\mathcal F$,
$D_p'(0)e_2=\partial_\omega\mathcal F/R$
und $D_p(0)e_2=0$. Daraus folgt

$$
(\det D_p)'(0)
=g^2 R\omega A_{\ell_a}
     \det\partial_{R,\omega}(b,G)
=8\omega^4(1+o(1)) .
$$

Die lokale Faktorisierung ist
$\det D_p=\lambda(\lambda^2+\omega^2)
(\lambda-\lambda_R)C(\lambda,\omega)$
mit $C(0,\omega)\to8/3$ aus den beiden
Grenzfunktionen. Also

$$
\lambda_R=-3\omega^2+o(\omega^2)<0 .
$$

Staerker als ein rein normaler Test: Alle
nicht durch die euklidischen Symmetrien
bedingten Exponenten sind stabil.

## Warum dies auch lokale nichtlineare Stabilitaet liefert

Speichere die beiden positiven Gaussprofile
im zugehoerigen Produkt-Hilbertraum als
Mittel der Ortsfeatures $\phi(x)$.
Diese Features sind glatt mit beschraenkten
Ableitungen; der Speicher folgt exakt
$\dot m=\phi(x)-m$. Die Kopfgleichung ist
eine glatte Auswertung der beiden Speicher
mit der gegebenen Vorzeichendifferenz.

Die Ableitung der Zeit-$2\pi/\omega$-Abbildung
ist auf dem Speicher $e^{-2\pi/\omega}I$
plus kompakter Rueckwirkung: Die neue
Speichervariation ist ein Zeitintegral
stetiger endlich-rangiger Kopfeintraege.
Der Kopf selbst ist endlichdimensional.
Alle Multiplikatoren ausserhalb dieses
stabilen essentiellen Radius berechnen sich
aus der obigen Charakteristik. Dazu
entwickelt man einen periodischen
Floquet-Eigenvektor im mitdrehenden Rahmen
in Fouriermoden; die Speichervariation
wird fuer $\Re\lambda>-1$ durch ihre
konvergente Altersfaltung bestimmt.
Fuer einen verallgemeinerten periodischen
Vektor kaeme eine linear in der Zeit
wachsende Komponente hinzu. Pro
Fourierfrequenz wuerde diese eine
verallgemeinerte Nullrichtung des
betreffenden charakteristischen Blocks
benoetigen, was dessen einfache Nullstelle
ausschliesst. Die sechs neutralen Richtungen
(in 3D drei Translationen und drei
Rotationen) sind somit semisimpel.

Die euklidisch verschobenen und gedrehten
Kreise bilden eine lokale Familie von
Fixpunkten der Zeitabbildung. Ihre
Transversalrichtungen kontrahieren
nach einer genuegenden Zahl von Perioden;
die Iteration konvergiert lokal zu einem
Mitglied der Familie. Damit ist der
vorbereitete Kreis fuer die rauschfreie
untrunkierte Gleichung lokal orbital
asymptotisch stabil.

[Oza et al.](https://math.mit.edu/sites/bush/wp-content/uploads/2014/08/Oza-PhF-2014.pdf)
sind der analoge Vergleich fuer stabile
Memory-Kreisbahnen in einem extern
rotierenden Bad. Hier wird weder ein
Bad noch eine auessere Zentrierung
benutzt. Die [festen Quadraturen](../../tests/test_fifo_free_circle_continuum.py)
pruefen beide Bilanzen und die
charakteristischen Ableitungen bei zwei
festen Frequenzen; sie ersetzen den
Stabilitaetsbeweis nicht.

**Grenze.** Dies schliesst einen lokal
selbsterneuernden klassischen Einzeltraeger
im offenen Raum nicht mehr grundsaetzlich aus.
Kleines Rauschen, endlicher FIFO und Formation
vom leeren Start sind hier nicht kontrolliert.
Bei langsamer Rotation ist nur $e^{-\pi/\omega}$
der Spur aelter als eine halbe Runde; eine
geometrische Kreisbahn ist keine gleichmaessig
belegte oder topologisch geschuetzte Schleife.
Keine Aussage ueber ein autonomes Paar.
