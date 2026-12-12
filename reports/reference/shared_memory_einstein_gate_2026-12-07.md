# Zwei notwendige Tests fuer den Einstein-Grenzfall

Stand: 2026-12-07. Analytischer Test am
[gemeinsamen klassischen Feld-Speicher-Modell](shared_memory_rotating_carrier_2026-12-06.md).
Kein neues Feld, keine Simulation und keine Quantisierung des Modells.

**Ergebnis.** Die vorhandenen skalaren Wellen- und Speicheranteile
haben um einen raeumlich isotropen Hintergrund keine der beiden
linearen Tensorpolarisationen der Einstein-Gravitation.
Ausserdem ist die gespeicherte Energie allein keine erhaltene
Quelle, sobald sie mit der Welle Energie austauscht. Den
klassischen Paartest koennen diese Befunde nicht ersetzen oder
widerlegen; sie sperren seine Umdeutung als Einstein-Grenzfall.

## Ein Feld mit Fernantwort ist noch keine Tensorwelle

Die beiden Komponenten jedes Feldes $u,m$ im Referenzmodell
rotieren **intern**. Unter raeumlichen Rotationen sind sie Skalare.
Loese bei einem raeumlich homogenen, isotropen Hintergrund die
lineare Antwort in Fouriermoden auf. Bei $k\ne0$ lasse eine
Drehung um die Achse $k$ den Wellenvektor fest. Die skalaren
Amplituden bleiben dabei invariant. Jeder rotationsvertraegliche
lineare symmetrische Tensorreadout aus ihnen hat daher die Form
$A(\omega,k)\delta_{ij}+B(\omega,k)k_i k_j$. Das gilt auch
fuer nichtlokale lineare Filter. Die transversale spurfreie
Projektion beseitigt beide Terme: Sie ergibt exakt null.

Eine raeumliche Vektorvariable haette unter dieser Drehung
Helizitaeten $0,\pm1$, nicht $\pm2$. Daher kann auch sie allein
keinen linearen Tensorreadout mit Helizitaet $\pm2$ treiben.
Eine antisymmetrische raeumliche Zweiform in 3D ist dazu dual
zu einem Vektor und aendert den Schluss nicht. Die beiden
Tensorpolarisationen der linearisierten Einstein-Vakuumwelle
rotieren dagegen mit dem doppelten Winkel, siehe
[Eardley, Lee und Lightman, Abschnitt III C](https://ntrs.nasa.gov/citations/19730018610).
Die Auswahlregel trifft weder anisotrope Hintergruende noch
nichtlineare neue kollektive Freiheitsgrade. Ein skalarer
masseloser Pol allein, selbst bei echter Reichweite, besteht
diesen Test nicht.

**Nichtlinearer Nullvergleich.** Auch ein nichtverschwindender
quadratischer Tensorreadout ist noch kein eigener Wellenpol.
Im getrennten **freien, bereits quantisierten** Vergleich
eines masselosen Skalars $\chi$ in $3+1$ Dimensionen erzeuge
$O_e=e_{ij}:\partial_i\chi\,\partial_j\chi:$ mit einer festen
transversalen spurfreien Polarisation $e$.
Vom Vakuum aus erzeugt dieser Operator zwei Quanten, nicht eines.
In Einheiten mit Wellengeschwindigkeit eins ist fuer
$s=\omega^2-|k|^2>0$ im Schwerpunkt
$|\mathbf p|=\sqrt{s}/2$. Ein Boost entlang $k$ aendert
die transversalen Komponenten von $e$ nicht. Das Matrixelement
ist proportional zu $e_{ij}p_i p_j$ und damit von Ordnung $s$;
das integrierte Zweikoerper-Phasenraummass ist in $3+1$
Dimensionen fuer zwei masselose Quanten konstant. Die positive
Spektraldichte dieser Polarisation ist folglich proportional
zu $\mathbf1_{\omega>0}\mathbf1_{s>0}s^2$, ohne Delta-Anteil bei
$s=0$. Das ist ein Kontinuum, kein isolierter masseloser
Tensorpol. Zur allgemeinen Spektralzerlegung des Stresstensors
siehe [Cappelli, Friedan und Latorre](https://doi.org/10.1016/0550-3213(91)90102-4).
Dieser freie Vergleich entscheidet nicht, ob eine wechselwirkende
Memory-Dynamik einen neuen kollektiven Tensorpol bilden kann.

## Quellenprobe direkt an der gemeinsamen Energie

Schreibe $F(u)=(g+h|u|^2)u$ und zerlege die Energiedichte in
Wellenanteil $e_u$, Speicheranteil $e_m=(|m_t|^2+\Omega^2|m|^2)/2$
und Kopplungsanteil $e_{\rm int}=-F(u)\cdot m$. Die Feldgleichungen
liefern mit $j_{u,i}=-c^2u_t\cdot\partial_i u$

$$
\begin{aligned}
\partial_t e_u+\nabla\cdot j_u &= m\cdot DF(u)u_t=:X,\\
\partial_t e_m &= F(u)\cdot m_t=:Y,\\
\partial_t e_{\rm int}&=-X-Y.
\end{aligned}
$$

Bei einer Gewichtung $\gamma_u e_u+\gamma_m e_m+\gamma_{\rm int} e_{\rm int}$
mit Fluss $\gamma_u j_u$ bleibt
$(\gamma_u-\gamma_{\rm int})X+(\gamma_m-\gamma_{\rm int})Y$ als lokale Quelle.
Die beiden Austauschterme lassen sich auch **integriert** unabhaengig
einschalten: Glatte kompakte Anfangsdaten mit $m_t=0$ und
gleichgerichteten $u,u_t,m$ koennen $\int X>0$ geben.
Mit $u_t=0$ und gleichgerichteten $u,m_t$ kann stattdessen
$\int Y>0$ sein. Daher sind gleiche Gewichte notwendig und
hinreichend dafuer, dass diese Energiekombination fuer alle
Praeparationen erhalten ist. Ein anderer regulaerer Fluss mit
verschwindendem Randterm kann den integrierten Fehler nicht
wegdefinieren. Das ist eine Aussage fuer konstante Gewichte
in dieser Zerlegung, kein Eindeutigkeitssatz fuer alle
moeglichen Stroeme.

Eine lineare metrische Kopplung
$\tfrac12\int h_{\mu\nu}T^{\mu\nu}$ an eine symmetrische
Quelle braucht unter
$\delta h_{\mu\nu}=\partial_\mu\xi_\nu+\partial_\nu\xi_\mu$
die Erhaltung $\partial_\mu T^{\mu\nu}=0$: Nach partieller
Integration ist ihre Variation $-\int\xi_\nu\partial_\mu T^{\mu\nu}$.
Die reine Speicherenergie scheitert bereits an der
Energiebilanz. Die erhaltene **Gesamtenergie** ist nur ein
Teil dieses Tests. Sie liefert weder den relativistischen
Stresstensor noch dessen universelle Rueckwirkung.
[Weinbergs Soft-Theorem](https://doi.org/10.1103/PhysRev.135.B1049)
verknuepft Universalitaet und Spin zwei erst unter
zusaetzlichen Annahmen an den Lorentz-invarianten
Streugrenzwert; es kann diese Voraussetzungen nicht begruenden.

## Entscheidung fuer den Gravitationsast

Keine weitere Abstimmung skalarer Fernantworten als Test des
Einstein-Grenzfalls. Ein Kandidat muss zuerst aus derselben
Dynamik eine eigenstaendige langwellige Antwort mit beiden
Tensorpolarisationen und einen erhaltenen Quellenkanal fuer
Traeger, Speicher und deren Austausch angeben. Beides sind
notwendige, keine hinreichenden Kriterien. In einer spaeteren
Quantenvariante mit erhaltenem Lorentz-kovariantem
Energie-Impuls-Tensor ist zudem die
[Weinberg-Witten-Schranke](https://hep.physics.uoc.gr/Erasmus-IP-2013/files/lectures/chiral-symmetry/Weinberg-Witten.pdf)
zu beachten. Ihre Voraussetzungen sind beim jetzigen klassischen
Modell nicht gezeigt. Der Befund waehlt daher keine neue
Mikrodynamik und ist kein allgemeines No-go fuer emergente Gravitation.
