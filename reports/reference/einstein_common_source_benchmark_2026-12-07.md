# Ein gemeinsamer Quelltest fuer Materie und laufende Wellen

Stand: 2026-12-07. Klassische Einstein-Referenz fuer den
[Tensor- und Quelltest](shared_memory_einstein_gate_2026-12-07.md).
Kein aus Memory hergeleiteter Kanal, keine neue Grunddynamik und
kein Versuch, einen Gravitationskoeffizienten zu fitten.

**Ergebnis.** Ein $1/r$-Potential fuer ruhende Massen und zwei freie
Tensorwellen koennen getrennt vorliegen. Zusammen testen sie noch
nicht die Einstein-Kopplung. Eine einzige, an ruhenden Quellen
normierte lineare Antwort muss auch gleich- und gegenlaeufige
Energiefluesse unterscheiden. Kein Readout nur aus Energiedichte
und raeumlichem Druck kann das.

Der [erhaltene Quadrupol-Paartest](einstein_quadrupole_pair_2026-12-11.md)
benutzt dieselbe Normierung in einem getrennten Quantenreferenzarm.
Er berechnet eine gemischte Phase und kontrolliert den Kontrast,
ohne im einzelnen Zweig Gesamtmasse oder Schwerpunkt zu aendern.

## Eine Normierung, drei erhaltene Testquellen

In $3+1$ Dimensionen, mit $c=1$ und Signatur $(-,+,+,+)$,
gilt in harmonischer Eichung
$\Box\overline h_{\mu\nu}=-16\pi G T_{\mu\nu}$ und
$h_{\mu\nu}=\overline h_{\mu\nu}-\eta_{\mu\nu}\overline h/2$,
wobei $\overline h=\eta^{\mu\nu}\overline h_{\mu\nu}$.
Die bilineare Antwort zwischen zwei konservierten externen
Testquellen $T,T'$ ist daher bei raumartigem Transfer
proportional zu

$$
\frac{1}{q^2}\left(T_{\mu\nu}T'^{\mu\nu}
 -\tfrac12 T^\mu{}_\mu\,T'^\nu{}_\nu\right).
$$

Der Vergleich benutzt dieselbe Normierung und denselben
Transfer fuer alle Arme. Eichanteile proportional zu $q_\mu$
fallen wegen $q_\mu T^{\mu\nu}=q_\mu T'^{\mu\nu}=0$ weg.
Dies ist der linearisierte Einstein-Propagator an
konservierten Quellen, nicht eine Aussage ueber ein
isoliertes Helizitaetsfeld ausserhalb seiner Massenschale.

Waehle $q^\mu=(0,k,0,0)$ mit $k\ne0$. Fuer gleiche
Energiedichteamplituden $\rho$ setze $D^{\mu\nu}=\rho n^\mu n^\nu$
mit $n=(1,0,0,0)$ und $L_\pm^{\mu\nu}=\rho l_\pm^\mu l_\pm^\nu$
mit $l_\pm=(1,0,0,\pm1)$. Alle drei Fourierquellen erfuellen die
Erhaltungsbedingung. $D$ bedeutet ruhende Materie ohne Druck,
$L_\pm$ idealisiert laufende Strahlung mit gleicher Energiedichte
in entgegengesetzten Richtungen. Es sind Testtensoren am
festen Transfer, keine Behauptung, dass ein einzelner
endlicher Strahl stationaer sein muss.

Der Zaehler ist $\rho^2[(a\cdot b)^2-a^2b^2/2]$
fuer die jeweiligen Vektoren $a,b$. Durch den
$D$-$D$-Wert $\rho^2/2$ dividiert, ist die Zielantwort

| Paar bei gleicher Energiedichte | Einstein-Zielantwort |
|---|---:|
| Ruhend / ruhend | $1$ |
| Ruhend / laufend | $2$ |
| Laufend / gleichlaufend | $0$ |
| Laufend / gegenlaeufig | $8$ |

Die Zahlen bezeichnen **nur die normierten Koeffizienten
der bilinearen Antwort** am angegebenen Fouriertransfer.
Sie sind keine universellen Kraft- oder Ablenkwinkelquotienten
fuer endliche Geometrien. Die qualitative Unterscheidung der
beiden Strahlrichtungen ist aus der schwachen Gravitation
von Licht bekannt, siehe
[Tolman, Ehrenfest und Podolsky](https://doi.org/10.1103/PhysRev.37.602)
und [Faraoni und Dumse](https://arxiv.org/abs/gr-qc/9811052).

## Welche Abkuerzungen der Test verwirft

- **Nur Energiedichte.** Alle vier Arme erhalten dieselbe
  Antwort. Selbst eine perfekte Anpassung an $D$-$D$ reicht nicht.
- **Ein Lorentz-skalarer linearer Kanal.** An einem
  symmetrischen konservierten $T^{\mu\nu}$ kann er nur dessen
  Spur lesen: Der einzige weitere Lorentz-skalar kontrahierte
  Term mit $q_\mu q_\nu$ verschwindet. Die spurfreien $L_\pm$
  entkoppeln. Ein bevorzugter Hintergrundvektor waere eine
  zusaetzliche Annahme, nicht dieselbe Lorentz-skalare Probe.
- **Nur freie transversale spurfreie Tensorwellen an $T_{ij}$.**
  Ruhende Materie hat $T_{ij}=0$ und damit keine statische
  Antwort dieses Kanals. Auch mit einem getrennt hinzugefuegten
  Dichtekanal bleiben die beiden Strahlrichtungen ununterscheidbar:
  $L_+$ und $L_-$ haben identisches $T_{ij}$ und $T^{00}$.
  Sie unterscheiden sich in $T^{0z}$, zugleich Energiedichtefluss
  und Impulsdichte in Einheiten mit $c=1$.
  Im Einstein-Zaehler wechselt genau der Beitrag
  $-2T^{0z}T'^{0z}$ zwischen diesen Armen sein Vorzeichen.

Die Newton-Antwort der Einstein-Referenz kommt nicht aus
einer zusaetzlichen frei propagierenden Skalarwelle.
Im statischen Staubarm hat nur $\overline h_{00}$ eine
direkte Quelle; die Spurumkehr gibt $h_{00}=\overline h_{00}/2$
und $h_{ij}=(\overline h_{00}/2)\delta_{ij}$, also eine
Newton-Antwort bei exakt verschwindendem freiem Tensoranteil.
Der volle, durch die Einstein-Gleichungen verbundene
Quellenkanal beschreibt sowohl diesen Zwangsanteil als
auch den dynamischen Tensoranteil.

## Was bekannte Emergenz-Referenzen bereits leisten

- [Gu und Wen, Abschnitte VIII und IX](https://arxiv.org/abs/0907.1203v3):
  Lokale Qubitmodelle auf einem vorgegebenen Gitter koennen
  im L-Typ zwei lueckenlose Helizitaeten $\pm2$ als niedrige
  Anregungen liefern, aber mit $\omega\propto |k|^3$.
  Die lineare Dispersion des N-Typs ist in der Arbeit
  nicht verlaesslich abgeleitet. Die Deutung von Defekten
  als Masse und Impuls ersetzt dort keine Pruefung der
  gemeinsamen Einstein-Materieantwort.
- [Carone, Erlich und Vaman, Gleichungen (3.20)--(3.26)](https://arxiv.org/abs/1610.08521):
  Der schaerfere Positivvergleich gewinnt im grossen-$N$-Grenzfall
  bei feingestimmter Minkowski-Vakuumwahl einen zusammengesetzten
  masselosen Pol mit der oben verwendeten Einstein-Tensorstruktur.
  Quantentheorie, Diffeomorphismusinvarianz und eine
  mikroskopische Zwangsbedingung fuer den Energie-Impuls-Tensor
  sind dort Voraussetzungen. Das zeigt, was eine gemeinsame
  Antwort aus mehreren Materiekomponenten liefern kann,
  nicht dass diese Voraussetzungen aus unserem Memory folgen.

**Konsequenz fuer Paper II.** Wenn ein Memory-Kandidat einen
Tensorpol liefert, ist der naechste Quellenvergleich diese
eine Bilinearform mit einer Normierung, nicht ein separater
Fit pro Materieart. Im Modell selbst muessen die Bedeutung
von $T^{00},T^{0i},T^{ij}$ und ihre lokale Erhaltung aus
derselben Dynamik folgen. Externe Testtensoren koennen nur
die Antwort pruefen, nicht die Herkunft dieser Groessen
beweisen. Ein Pass waere weiterhin ein linearer Grenzfall,
keine Herleitung der nichtlinearen Einstein-Gleichungen
oder der Quantenregeln.
