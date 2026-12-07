# Gleiche Traegerform ohne eigenen Speicher

Stand: 2026-12-07. Entscheidungstest am vorhandenen
[klassischen 3D-Referenzmodell](shared_memory_rotating_carrier_2026-12-06.md).
Keine neue Grundregel, keine Simulation und keine Ableitung aus FIFO.

**Ergebnis.** Eine lokale Feldgleichung ohne eigenen Speicher kann
die statische Energie und alle rotierenden Feldprofile bei einer
festen Frequenz exakt reproduzieren. Form, Groesse und Frequenz
dieser Traeger identifizieren daher keinen Zeitkernel. Ein
Vergleich bei einer zweiten Frequenz oder bei gleicher sichtbarer
Praeparation und verschiedenem Speicherzustand trennt die Modelle.

## Ein staerkerer Vergleich als eine reine Formkontrolle

Schreibe $F(u)=(g+h|u|^2)u$ und
$U(u)=a|u|^2/2+b|u|^4/4+k|u|^6/6$ wie im Referenzmodell.
Bei $z=\omega^2<\Omega^2$ und gemeinsamer interner Rotation ist
der Speicher $m=F(u)/(\Omega^2-z)$. Im rotierenden Funktional
fuehrt seine Elimination zum effektiven Potential

$$
U(u)-\frac z2|u|^2-\frac{|F(u)|^2}{2(\Omega^2-z)}.
$$

Fixiere vorab $z_0\in(0,\Omega^2)$, etwa die Frequenz eines
bekannten Profils. Betrachte dieselbe Feldenergie fuer statische
Konfigurationen nach Minimierung ueber $m$, aber eine
instantane, nur von $u,u_t,\nabla u$ abhaengige Lagrangedichte

$$
\mathcal L_{\mathrm I}
=\frac12|u_t|^2 + \frac{\alpha}{2}|\partial_tF(u)|^2
-\frac{c^2}{2}|\nabla u|^2-U(u)+\frac{|F(u)|^2}{2\Omega^2},
\qquad \alpha=\frac1{\Omega^2(\Omega^2-z_0)}.
$$

Die kinetische Matrix $I+\alpha DF(u)^\top DF(u)$ ist positiv.
Es gibt keinen unabhaengigen Speicheranfangswert. Die statische
Energie ist fuer jede Konfiguration von $u$ dieselbe wie im
minimierten Vollmodell. Im mitrotierenden System ersetzt die
instantane Theorie $1/(\Omega^2-z)$ durch $1/\Omega^2+\alpha z$,
weil $\partial_tF=\omega JF$ gilt. Bei $z=z_0$ stimmen die
stationaeren Variationsgleichungen daher fuer jedes Ortsprofil
exakt ueberein. Es wurde nur nach der einen vorab gewaehlten
Frequenz abgeglichen, nicht nach einzelnen Profilen. Dass der
fruehere, bei $z=0$ in **Wert und Steigung nach $z$** abgeglichene
Vergleich keine solchen Traeger hat, bleibt richtig: Er behaelt
andere Informationen fest.

## Was die Modelle trennt

- **Eine zweite Frequenz.** Fuer die inverse lineare Antwort im
  Vakuum bei gleichem Raumimpuls gilt exakt

  $$
  D_{\rm voll}-D_{\rm I}
  =-\frac{g^2 z(z-z_0)}
         {\Omega^2(\Omega^2-z)(\Omega^2-z_0)} .
  $$

  Der Unterschied ist fuer $0<z<\Omega^2$, $z\ne z_0$, nicht null.
  Das prueft Dynamik im Medium, noch keine Antwort eines Traegers.
- **Gleiche sichtbare Praeparation.** Ein Eingriff nur in $m_t$
  bei festem $u,u_t,m$ laesst auch $u_{tt}$ am Start unveraendert,
  aendert aber $u_{ttt}$ um $DF(u)^\top\delta m_t$ im Eingriffsgebiet.
  Eine deterministische, wohldefinierte zweite Ordnung fuer $u$
  allein hat bei identischen Cauchy-Daten nur eine Zukunft und kann
  die zwei Arme nicht gleichzeitig reproduzieren. Die
  [Laufzeitrechnung am getrennt praeparierten Paar](shared_memory_two_carrier_arrival_2026-12-06.md)
  zeigt dazu eine erreichte, traegerabhaengige Speicherantwort im
  Kern von B. Eine Messung bleibender relativer Aenderung folgt
  daraus nicht. Eine Gleichung mit weiteren Anfangsdaten wird von
  diesem Vergleich nicht ausgeschlossen.

Auch die im konkreten Modell festgelegte Noether-Ladung wird
durch den Profilabgleich nicht festgelegt. Bei $\omega=\sqrt{z_0}$
uebersteigt sie im Vollmodell die der Sofortkontrolle um
$\omega[(\Omega^2-z_0)^{-2}-\alpha]\int |F(u)|^2\,dx>0$.
Das ist kein Experiment mit elektrischer Ladung, sondern eine
weitere nicht abgeglichene Observable.

## Konsequenz fuer die Richtungsentscheidung

Keine weiteren Standbilder oder Paarvergleiche nur bei einer
festen Frequenz als Identifikation von Memory behandeln. Auch
bekannte Q-Ball-Modelle zeigen phasenabhaengige Anziehung und
Abstossung ohne den hier verwendeten eigenen Speicheroszillator
([Bowcock, Foster und Sutcliffe, Abschnitt 4](https://arxiv.org/abs/0809.3895v2),
dort in $1+1$ Dimensionen). Der naechste sinnvolle Test im
vorhandenen gemeinsamen Zustand waere eine vorab definierte
relative Kernkoordinate nach einem A-Eingriff, bei gleichen
Anfangsdaten in B und abgeglichenem direktem Wellensignal.
Der Sofortvergleich hat kein $m_t$, das man gleichartig stoeren
koennte. Abzugleichen waere deshalb das bei B einlaufende
$u$-Signal im jeweiligen Sender-allein-Versuch, nicht der
Speicherimpuls selbst. Wenn in einem vorab festgelegten
Nachlauffenster kein vom Einzeltraeger- und Sofortvergleich
unterscheidbares Kernsignal vorhergesagt werden kann, kein
weiterer Paarlauf und keine neue Grunddynamik aus diesem
Referenzmodell ableiten. Keine Aussage ueber die Entstehung
von Quantenmechanik oder Gravitation.
