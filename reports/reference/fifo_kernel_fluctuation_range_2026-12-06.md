# Fluktuationen ersetzen keinen Fernwirkungskanal

Stand: 2026-12-06. Analytischer Referenzvergleich, keine Modellfreigabe,
keine neue Trajektorie.

**Entscheidung.** Ein schwingender Kernel ist auf zwei Ebenen zu
unterscheiden. Eine Amplitude aus Registern kann die Dynamik eines
Traegers aendern, liefert aber fuer sich keine getrennt praeparierbare
zweite Historie. Und auch falls zwei Traeger und ihr gaussfoermiger
Modenkanal schon vorausgesetzt werden, erzeugen weder klassische
thermische noch quantenmechanische Grundzustandsfluktuationen aus
diesem Kanal eine Fernkraft. Die beiden Effekte sind nicht gleich,
fallen aber beide schneller ab als die urspruengliche Kreuzkopplung.

## Was bereits vor der Rechnung feststeht

- Die [interne Modulation](fifo_internal_kernel_pentagon_2026-11-29.md)
  benutzt die Phase eines vorhandenen Speichermodus. Im
  [Vergleich mit direktem Registerkanal](fifo_pentagon_pair_2026-11-29.md)
  aendert das Abschalten der Modulation den Energieaustausch kaum.
- Der [reine Modenkanal](fifo_pentagon_mode_pair_2026-11-29.md)
  besteht einen begrenzten A-auf-B-Test: Eine in A angeregte Mode
  setzt eine separat praeparierte Mode von B in Bewegung. Zwei
  Historien und die reziproke Kreuzenergie sind Inputs. Zwei exakt
  unangeregte klassische Referenzbahnen erfahren keine Kreuzkraft. Das ist
  der Anlass fuer die Gegenprobe, nicht ihr Ergebnis.

Bei einer Amplitude, die nur aus der jeweils eigenen Historie
berechnet wird, bleiben zwei unabhaengig getriebene Kopien unabhaengig:
Ihr Uebergang faktorisiert, auch wenn beide dieselbe adaptive Regel
benutzen. Eine gemeinsame externe Zufallszahl korreliert die Kopien,
ermoeglicht aber ohne Rueckwirkung auf diese Zahl keine Antwort auf
einen Eingriff nur in A. Ein innerhalb einer Historie abgeleiteter
Paarzustand ist dadurch nicht ausgeschlossen. Er muesste separat
gezeigt werden; die zeitliche Modulation ist kein Ersatz dafuer.

## Eine Gegenprobe am gesetzten Modenkanal

Halte den Schwerpunktabstand $r$ fest. Betrachte eine massennormierte
Komponente pro Traeger, friere ihre gleiche positive Eigenfrequenz
$\omega$ ein, und lasse die FIFO-Writes fuer diese statische Probe aus.
Die nichtverschwindende Kreuzsteifigkeit ist

$$
g(r)=\gamma\exp[-r^2/(2\sigma^2)],\qquad
H_r=\tfrac12(p_A^2+p_B^2)+\tfrac12\omega^2(q_A^2+q_B^2)+g(r)q_Aq_B,
\qquad 0<|\gamma|<\omega^2 .
$$

Die Normalmoden haben Steifigkeiten $\omega^2\pm g$. Im klassischen
Energieminimum ist die Kraft null. Im klassischen kanonischen Ensemble
bei Temperatur $T>0$ ergibt das Gaussintegral fuer die freie Energie,
relativ zu unendlicher Trennung,

$$
\Delta\mathcal F_T(r)=\frac{k_B T}{2}\log(1-g^2/\omega^4),\qquad
F_T(r)=-\frac{k_BT}{\sigma^2}\frac{r g^2}{\omega^4-g^2}.
$$

Werden die beiden Normalmoden stattdessen **vorausgesetzt quantisiert**,
ist die entsprechende Grundzustandsenergiedifferenz

$$
\Delta E_0(r)=\frac{\hbar}{2}
  [\sqrt{\omega^2+g}+\sqrt{\omega^2-g}-2\omega]
  =-\frac{\hbar g^2}{8\omega^3}+O(g^4).
$$

Die Ableitung liefert fuer grosse Abstaende
$F_0(r)=-\hbar r g^2/(4\sigma^2\omega^3)+O(rg^4)$.
Beide Kraefte sind bei $r>0$ attraktiv und fallen wie
$r\exp(-r^2/\sigma^2)$. Das folgt nicht aus einem Fit:
Vorzeichenwechsel von $g$ vertauscht beide Normalmoden, also beginnt
der Energieunterschied quadratisch in der ohnehin kurzen Kopplung.
[Tkatchenko, Ambrosetti und DiStasio](https://arxiv.org/abs/1210.8343)
verwenden dieselbe Grundzustandsmethode fuer Dispersionskraefte,
aber mit physikalischer Dipolkopplung statt mit dem FIFO-Gaussprofil.

## Konsequenz fuer den Durchstich

Die klassische thermische Gegenkraft ist keine Nullpunktskraft.
Umgekehrt ist eine Anziehung ohne klassische Anfangsanregung in
diesem Vergleich keine Herleitung von Quantenmechanik oder Gravitation.
Es gibt keinen daraus folgenden $1/r^2$-Schwanz, keine Testung
universeller Kopplung an Traegheit und keinen raeumlichen
Propagationsnachweis. Ein Kraftmesswert allein trennt klassische
Fluktuation und Quantenantwort nicht. Der Befund gilt fuer diesen
statischen Vergleich mit fester Kanalform und positiver
Mindestfrequenz, nicht fuer eine kollektive Dynamik mit eigenem
langreichweitigem Modus.
Fuer den nativen Pfad bleibt die erste Frage unveraendert:
Woher kommen zwei getrennt praeparierbare Traeger und ihr Kanal?
