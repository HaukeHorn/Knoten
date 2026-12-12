# Erster konservativer Paarvergleich zweier FIFO-Sechsecke

Stand: 2026-11-29. Zwei Kopien des
[isolierten Referenzsechsecks](fifo_center_free_hexagon_2026-11-24.md),
jeweils mit eigenem Rotor und derselben kanonischen Schreibkarte.
Ein fest gewaehlt gekoppelter Vergleich ueber zwei Writes und eine
ungekoppelte Kontrolle. Kein nativer Kandidatenlauf, kein Parameterscan.

**Ergebnis.** Eine reziproke Kraft zwischen den beweglichen Eintraegen
uebertraegt Impuls zwischen den Referenzknoten. Bei getrennten Writes
kann der jeweils aktive Rotor die gesamte Aenderung der lokalen
und gemeinsamen Energie bezahlen. Die ersten beiden Writes bleiben
zugelassen, aber ihre Kopierfehler sind nicht null. Bei gleichzeitigen
Schnitten fuehren die beiden Reihenfolgen trotz Energieerhaltung zu verschiedenen
Rotorenergien. Dies ist kein Nachweis eines gebundenen Paars.

## 1. Eine gemeinsame Energie, zwei Rotoren

Setze mit den Registerorten $Y_A,Y_B$ und dem symmetrischen
Gauss-Kernel $K_\sigma(d)=\exp(-|d|^2/(2\sigma^2))$

$$
V(Y_A,Y_B)=\frac{g}{H_AH_B}\sum_{j,k}K_\sigma(y_{A,j}-y_{B,k}),
\qquad E_{\rm tot}=H_A^{\rm int}+H_B^{\rm int}+V+R_A+R_B,
\quad R_\ell=\frac{\pi_\ell^2}{2M_{s,\ell}} .
$$

Dieses Paarpotential ist eine deklarierte Modellwahl.
Die Kraefte sind die jeweiligen negativen Gradienten
derselben Energie. Im Flug wirken die Registerpaare
gleich stark und entgegengesetzt; ihre Drehmomente
sind zusammen null, nicht notwendig pro Knoten.
Damit bleiben Gesamtimpuls und gesamter Drehimpuls
erhalten, waehrend die einzelnen Knoten Impuls
und Drehimpuls austauschen duerfen. Die Rotoren
laufen bis zu ihren Schnitten frei. Die gemeinsame
Energie erlaubt keine automatische Fortsetzung
des isolierten Stabilitaetsbeweises, der einzelne
Erhaltungsgroessen fixiert hat.

Schreibt nur $\ell$, wird sein Orts- und Impulsregister
kanonisch transformiert. Der andere Rotor bleibt
unveraendert, und der schreibende zahlt

$$
R_\ell^+=R_\ell^--\Delta_\ell H_\ell^{\rm int}-\Delta_\ell V.
$$

Der positive ausgehende Impuls bestimmt die naechste
Zeit. Dies ist nur moeglich, wenn $R_\ell^+>0$.
Die Schreibkarte ist aequivariant unter raeumlichen
Translationen und Drehungen; am Schnitt erhaelt
sie die raeumlichen Impulse und den Drehimpuls
auch **je Knoten**. Der Impulsaustausch zwischen
Knoten geschieht zwischen den Schnitten, nicht
durch einen ersetzten externen Kick. Bei einheitlichen
Registern ersetzt ein Write nur eine Zeile in der
gelesenen Ortsmenge. Weil $0\le K_\sigma\le1$,
gilt selbst bei einer ungenauen Kopie
$|\Delta_\ell V|\le |g|/H_\ell$.
Die lokale Arbeit kommt daneben hinzu.

Fuer schwache Kopplung ist auf einem festen,
nicht streifenden Ereignispraefix mit getrennten
Schreibzeiten schon die Fuehrungsordnung eindeutig.
Liegen die zwei ungekoppelten Ebenen axial im
Abstand $R$ mit $z_A-z_B=-R$, dann gilt im Flug

$$
\Delta P_{A,z}
=-\frac{gR}{\sigma^2}\int \overline{K_\sigma(d^{\,0}_{jk}(t))}\,dt
+O(g^2),\qquad
\Delta P_{B,z}=-\Delta P_{A,z}.
$$

Der Strich mittelt die Registerpaare, $d^{\,0}$
bezeichnet den ungekoppelten Flug. Fuer $g<0$
wirkt die Fuehrungsordnung anziehend.
Das Vorzeichen kommt aus dem gesetzten Potential,
nicht aus einer abgeleiteten Ladung oder Masse.

## 2. Der feste versetzte Referenzfall

Zwei vorbereitete Ebenen im axialen Abstand eins,
Einzelradius $0.04$, $g=-0.01$, $\sigma=1$.
Die Uhren starten bei einem Viertel bzw. drei
Vierteln der Rotorstrecke, die Register an den
entsprechenden Punkten ihrer isolierten Fluege.
Erster Write: $B$, zweiter: $A$. Zwischen den
Ereignissen wird die gemeinsame Hamilton-Gleichung
numerisch integriert, ohne Zeitreset oder Parameteranpassung.

| Writer | Zeit | $\Delta P_{A,z}$ seit vorigem Ereignis | Lokale Arbeit | Gemeinsame Arbeit | Kopierfehler $\|b-y_2\|$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| $B$ | $0.261799$ | $+1.58690\cdot10^{-3}$ | $+1.49947\cdot10^{-6}$ | $+3.87061\cdot10^{-6}$ | $6.91614\cdot10^{-5}$ |
| $A$ | $0.785398$ | $+3.17266\cdot10^{-3}$ | $-8.51111\cdot10^{-6}$ | $+1.04001\cdot10^{-6}$ | $5.72464\cdot10^{-4}$ |

Der Energiefehler in diesem Vergleich bleibt
unter $1.4\cdot10^{-14}$. Die Rotorenergien der
jeweils schreibenden Partner sind danach
$0.4559399563$ bzw. $0.4559527975$.
Der ungekoppelte Vergleich gibt dieselben ersten
Ereigniszeiten und Kopierfehler unter
$2\cdot10^{-12}$. Die Uhren der gekoppelten
Partner verlassen aber die Schnitte mit verschiedenen
Impulsen. Spaetere Ereigniszeiten sind daher
nicht durch den Takt der Kontrolle festgelegt.
Zwei erfolgreiche Writes messen weder Langzeitbindung
noch Stabilitaet gegen groessere gegenseitige Stoerungen.

## 3. Gleichzeitigkeit ist nicht durch die Einzelregeln festgelegt

Die kanonischen Karten $C_A,C_B$ der beiden
Register kommutieren. Das genuegt nicht fuer
die **Rotor**karten auf der gemeinsamen Energie.
Definiere die gemischte Differenz

$$
W_{AB}=V(C_AC_B q)-V(C_A q)-V(C_B q)+V(q).
$$

Bei Reihenfolge $AB$ gegenueber $BA$ gilt
$R_A^{AB}-R_A^{BA}=W_{AB}$ und
$R_B^{AB}-R_B^{BA}=-W_{AB}$.
Die Gesamtsumme stimmt in beiden Faellen.
Die Kopf-, Traeger- und Registerdaten nach den
beiden instantanen Writes sind gleich, die
spateren Laufzeiten im Allgemeinen nicht.

Bei zwei gleich orientierten, treuen Sechsecken
ersetzt jeder Write den alten Tail bei $c-u$
durch den Kopf bei $c+u$. Fuer gleiche Vektoren
$u$ in den Ebenen und deren axialen Abstand $R$
ergibt sich exakt

$$
W_{AB}=\frac{2g}{9}e^{-R^2/(2\sigma^2)}
\left(1-e^{-2|u|^2/\sigma^2}\right).
$$

Bei den obigen Parametern und simultan praeparierten
Referenzphasen ist das etwa $-4.30621\cdot10^{-6}$.
Die Reihenfolge ist physikalisch im Folgetakt
beobachtbar. Der Code lehnt einen Gleichstand ab,
statt willkuerlich eine Uhr zuerst zu buchen.
Das Beispiel betrifft die definierte Schnittregel;
eine glatte gemeinsame Schreibdynamik koennte einen
bestimmten Grenzfall waehlen, wurde hier aber nicht
konstruiert. Abhaengigkeit von benachbarten
Ereignisfolgen ist ein bekannter methodischer
Vergleichspunkt in
[Burden et al.](https://arxiv.org/abs/1407.1775),
kein Resultat ueber genau dieses FIFO-Modell.

## 4. Reichweite

Der [Referenzcode](../../experiments/current/reference/fifo_hexagon_pair.py)
und die [Kontrollen](../../tests/test_fifo_hexagon_pair.py)
pruefen konservative Flugkraefte und Drehmomente,
die zwei getrennten Writes samt Erhaltungssummen,
die ungekoppelte Kontrolle und die beiden
formalen Reihenfolgen am gleichen Schnitt.
Bei streifender oder reflektierender Uhr gilt
der aktuelle Referenzschritt nicht. Zwei Writes
belegen Interaktion im gesetzten Modell,
keine stabile Kopplung oder Synchronisation.

Der Gauss-Kernel bleibt fuer beschraenkte
Registerwolken kurzreichweitig; das ist kein
Nachweis einer Newton-Kraft. Der naechste
Diskriminator ist ein kontrolliertes schwaches
Kopplungsfenster, das neben dem Kopierfehler
die Einzelenergien, die Rotorreserve und den
Abstand der Schreibzeiten misst. Insbesondere
darf es nicht unbemerkt in die offene
Gleichzeitigkeitsregel laufen.

Das [begrenzte Kopplungsfenster mit Geschwindigkeitstest](fifo_hexagon_pair_window_2026-11-29.md)
prueft diesen Fall weiter: Die Historie ueberschreitet
zuerst ihre Toleranz. Eine separate Rechnung identifiziert
fehlende Galilei-Kovarianz am Write.
