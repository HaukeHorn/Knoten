# Kausale Welle mit Memory: Kraft, Phase und thermischer Kontrast

Stand: 2026-12-06. **Gesetzter skalarer Mediumvergleich**, keine
native Kopplungsregel. Anschluss an den
[passiven Abtastvergleich](fifo_passive_delay_entanglement_2026-12-06.md)
und die [zwei Bahnqubits](retarded_scalar_two_probe_entanglement_2026-12-06.md).

**Ergebnis.** Exponentielle Erinnerung als lokale Daempfung
einer Welle vertraegt sich mit Passivitaet, echtem Kausalrand
und einer statischen $1/r$-Antwort in drei Ortsdimensionen.
Dasselbe Medium bestimmt das Rauschen. Schwache Quellen
erzeugen im langen Vakuumvergleich bei erhaltener Phase
Verschraenkung; bei endlicher Temperatur bleibt eine
explizite geometrieabhaengige Dephasierung. Weder Welle noch
Bad oder Quantisierung werden aus dem FIFO abgeleitet.

## Wo die Erinnerung sitzen muss

Multipliziert man nur den masselosen retardierten
Wellenreadout $[k^2-(\omega+i0)^2]^{-1}$ mit einem
Exponentialfilter $(1-i\omega\tau)^{-1}$, so ist
der Imaginaerteil bei $0<k<\omega$ und $\omega>0$ negativ.
Dieser Zweig ist ausserhalb der Polstelle, also kein
Artefakt der Distribution am Pol. Der so gefilterte
homogene skalare Readout ist nicht passiv.

Setze stattdessen in Einheiten $c=\hbar=1$ eine lokale
Reibung mit exponentieller Erinnerung:

$$
\phi_{tt}-\Delta\phi+u=J,\qquad
\tau\dot u=-u+\gamma\phi_t,\qquad \gamma,\tau>0 .
$$

Fuer die retardierte Antwort startet $u$ ohne
Quellstoerung. Eliminieren liefert das gefaltete
Reibungsglied $\int_0^\infty(\gamma/\tau)e^{-s/\tau}
\phi_t(t-s,x)\,ds$. Eine quadratische
Reservoirreferenz entsteht durch lokale Oszillatoren
mit Energie $[p_\Omega^2+\Omega^2(q_\Omega-
g_\Omega\phi/\Omega^2)^2]/2$ und
$g_\Omega^2/\Omega^2=2\gamma/[\pi(1+\tau^2\Omega^2)]$.
Die Kosinustransformation gibt genau den
Reibungskern, der quadratische Gegenterm erhaelt
die statische Masselosigkeit. Das beschreibt den
linearen Mediumvergleich fuer verschmierte Quellen,
keine Konstruktion eines fundamentalen Hilbertraums aus
FIFO. Zum verwandten Reservoirmodell eines
absorbierenden Felds siehe [Philbin](https://arxiv.org/abs/1009.5005).

In der Konvention mit inverser Zeittransformation
$e^{-i\omega t}$ gilt

$$
\chi_R(\omega,k)=
 \left[k^2-\omega^2-\frac{i\gamma\omega}{1-i\tau\omega}\right]^{-1},
\qquad
G_R(\omega,r)=\frac{e^{i\kappa(\omega)r}}{4\pi r},
\quad
\kappa^2=\omega^2+\frac{i\gamma\omega}{1-i\tau\omega}.
$$

Der Zweig fuer $\omega>0$ hat $\operatorname{Im}\kappa>0$.
Der Imaginaerteil von $\chi_R$ ist dort positiv. In
der Zeit stammt die Ausbreitung aus der Wellengleichung;
der lokale Speicher kann sie nicht beschleunigen.
In der Duhamel-Form liegt jede Wirkungskette aus freien
Wellenschritten und ortsfesten Speicherzeiten innerhalb
des Wellenkegels. Bei $\omega=0$ bleibt exakt
$G_R(0,r)=1/(4\pi r)$. Lange Wellen besitzen zwar einen
langsamen diffusionsartigen Modus, aber keinen
parabolisch instantanen Quellvorlaeufer.

## Phase und Rauschen derselben Antwort

Nimm die gehaltenen Kugelprofile des
[Zwei-Bahnqubit-Vergleichs](retarded_scalar_two_probe_entanglement_2026-12-06.md)
und dasselbe rechteckige Zeitprofil fuer beide Quellen,
mit $F_T(\omega)=\int_0^T e^{i\omega t}\,dt$.
Fuer vier Zweigkombinationen ist die
Kreuzphase das Integral
$q_Aq_B\int |F_T(\omega)|^2\operatorname{Re}\chi_{ab}(\omega)
\,d\omega/(2\pi)$; $\chi_{ab}$ ist der ueber beide Kugeln
gemittelte Readout. Wegen Reziprozitaet und gemeinsamem
Zeitprofil bleibt keine antisymmetrische Phase zwischen
den Zweigpaaren. Nach Division durch T konzentriert sich
der Integralkern bei Frequenz null. Da die Kugeln der
beiden Stationen disjunkt sind, ist $\chi_{ab}$ beschraenkt
und bei null stetig. Die gemischte Phase pro $q_Aq_BT$
konvergiert damit gegen

$$
\mathcal K=\frac1{4\pi}
  (d_{00}^{-1}+d_{11}^{-1}-d_{01}^{-1}-d_{10}^{-1}).
$$

Die stationaere Kraft ist die Ortsableitung genau
dieses Zweigpotentials, nicht eine zweite Kalibrierung.
Vor kausalem Kontakt verschwindet die gemischte Phase;
die verbleibende Mischung lokaler Gaussphasen ist
in diesem Protokoll nicht verschraenkend.

Fuer die Dephasierung setze $f_i$ als Differenz der zwei
normierten Ortsprofile von Station $i$. Sie hat Integral
null. Schreibe $\chi^d_{ij}$ fuer $G_R$ zwischen $f_i,f_j$.
Im Gleichgewicht des quantisierten linearen Mediums
liefert die Fluktuations-Dissipations-Relation
das symmetrische Spektrum
$\nu_{ij}(\omega)=\coth(\beta\omega/2)\operatorname{Im}
\chi^d_{ij}(\omega)$, gerade in $\omega$.
Bei kleinem positivem $\omega$ ist
$\kappa=(1+i)\sqrt{\gamma\omega/2}+O(\omega^{3/2})$.
Der ortskonstante Term $i\kappa/(4\pi)$ aus der
Entwicklung von $G_R$ faellt in der Differenz weg.
Der naechste Term liefert

$$
\operatorname{Im}\chi^d_{ij}(\omega)
=\gamma\omega B_{ij}+O(\omega^{3/2}),\qquad
B_{ij}=-\frac1{8\pi}\iint f_i(x)|x-y|f_j(y)\,dx,dy .
$$

$B$ ist nichtnegativ als Matrix: Die Kopplung an
den inversen Bi-Laplace-Kern hat auf neutralen
Profilen die quadratische Fourierform
$\int \overline{\hat f_i(k)}\hat f_j(k)|k|^{-4}
\,d^3k/(2\pi)^3$. Die Neutralitaet kontrolliert
den Ursprung. Somit ist das Vakuumspektrum
von Ordnung $|\omega|$ und bei endlichem $\beta$
ist $\nu(0)=2\gamma B/\beta$.

## Gemeinsamer endlicher Referenztest

Fuer nichtnulliges $\mathcal K$ waehle gleiche Ladungen
beider Traeger so, dass die gemischte Phase den Betrag
$\pi$ hat. Im langen Halt gilt dann
$q_A^2=q_B^2\sim\pi/(T|\mathcal K|)$.
Die Gauss-Phasenkovarianz ist $q_A^2$ mal dem Zeitintegral
von $|F_T|^2\nu$ im Frequenzmass $d\omega/(2\pi)$.
Im Vakuum waechst das Integral hoechstens logarithmisch
mit T: Bei kleinen Frequenzen ist $\nu=O(|\omega|)$;
bei grossen reicht Beschraenktheit und
$|F_T|^2\le4/\omega^2$. Die Kovarianz verschwindet daher
wie $O(\log T/T)$ und der Referenzzustand wird
verschraenkt. Bei endlicher Temperatur folgt stattdessen

$$
\Sigma_\infty=\frac{2\pi\gamma}{\beta|\mathcal K|}B .
$$

Die Sichtbarkeiten $e^{-\Sigma_{ii}/2}$ und
$e^{-(\Sigma_{AA}+\Sigma_{BB}\pm2\Sigma_{AB})/2}$
bestimmen ueber das vorige Zweiqubit-Kriterium exakt
die Kontrastentscheidung des Grenzzustands. Das
Memory-Zeitmass $\tau$ aendert den Aufbau, nicht den
fuehrenden thermischen Niedrigfrequenzterm bei
festem $\gamma$. Die [festen Kontrollen](../../tests/test_drude_scalar_mediator.py)
pruefen die Antwort der lokalen Zustandsgleichungen
und den neutralen Kontrast.

Hier kommen Kausalrand, Kraft, Wirkung und Rauschen
aus einem lokalen **vorgegebenen** Medium. Das Bad hat
ein Ruhesystem, der Raum ist vorausgesetzt, und die
Quantenregeln sind Inputs. Weder Lorentz-Invarianz
des Mediums noch Einstein-Dynamik, universelle
Massenkopplung oder ein nativer Knotenmechanismus
werden dadurch behauptet.
