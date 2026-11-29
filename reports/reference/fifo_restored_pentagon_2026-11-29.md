# Lineare Stabilitaet des Galilei-kovarianten FIFO-Fuenfecks

Stand: 2026-11-29. Derselbe treue Fuenfschritt aus dem
[schwerpunkterhaltenden Referenzmodell](fifo_galilean_pentagon_2026-11-29.md).
Keine Aenderung an der Kopierkarte, den Koerpermassen oder
der vorbereiteten Schreibgeometrie. Kein nativer Lauf.

**Ergebnis.** Eine unabhaengige Speichermode ist auf der
gesamten Grundbahn unangesprochen. Aendert man nur ihre
Frequenz so, dass sie im Flug drei Viertel einer Periode
durchlaeuft, entfaellt die Querinstabilitaet. In der Ebene
bleibt die Rotor-Rueckwirkung entscheidend: Fuer den
Radius $1/25$ und $M_sL^2\ge16$ in den normierten Einheiten
zertifizieren Intervalle beschraenkte lineare innere
Stoerungen in der Ebene und quer dazu, nach
Symmetriereduktion. Bei $M_sL^2=1$ ist die gleiche
Bahn in der Ebene instabil. Die nichtlineare
Stabilitaet des neuen Fuenfecks ist offen.

## 1. Eine Aenderung, die die Grundbahn nicht beruehrt

Verwende die Massen $m=(1,\mu,\mu,\mu,\beta)^T$,
$\mu=1-\beta$, $\beta=(\sqrt5-1)/2$, die inverse
Massenmatrix $D$ und $M_{\rm tot}=\sum_i m_i$.
Die alte Grundbahn dreht an jedem Schnitt um
$\lambda=e^{2\pi i/5}$ und erfuellt
$\lambda^2-\beta\lambda+1=0$.
Sei

$$
g_0=(0,1,-\beta,1,0)^T,\qquad
g=g_0-\frac{2-\beta}{M_{\rm tot}}m .
$$

Die Massensubtraktion laesst $g^T\mathbf1=0$
und aendert keine Beobachtung auf der
schwerpunktzentrierten Grundbahn. In der
inversen Massenmetrik ist $g$ ausserdem
orthogonal zum relativen Kopf-Traeger-Kovektor
$e=(1,0,0,0,-1)^T$. An einem geschriebenen
Schnitt sind die Orte der drei Eintraege
proportional zu $(1,\lambda^{-1},\lambda^{-2})$,
ebenso ihre Impulse. Deshalb gilt

$$
g^Tq^+=0,\qquad g^TDp^+=0.
$$

Die Relationen bleiben im Flug erhalten:
$g$ ist innerhalb des entarteten
Schwerpunkt-Speicher-Oszillators eine eigene
harmonische Richtung und beginnt dort genau
bei null mit Geschwindigkeit null. Man darf
ihre Frequenz daher ersetzen, ohne die Bahn
ueberhaupt zu aendern. Mit $T$ als Flugzeit
ist die alte Frequenz $2\pi/T$; hier verwenden
wir $\Omega_g=3\pi/(2T)$. Der Rest bleibt
positiv quadratisch. Die Aenderung ersetzt
eine positive Steifigkeit durch eine andere,
sie fuegt keine Dissipation zu.

Der Zusatz ist translations-, rotations- und
Galilei-kovariant, da er nur $g^Tq$ liest.
Die Kopier- und Vergangenheitsdaten an den
Schnitten bleiben die des alten Fuenfecks.
Der aktive Rotor wird einmal mit
$\pi_s=M_sL/T$ vorbereitet; sein Nennwert
bleibt bei jedem Write erhalten.

## 2. Querflug und Takt-Rueckwirkung

Definiere die quadratischen Modenmatrizen

$$
V=\frac{ee^T}{e^TDe},\qquad
U=\frac{gg^T}{g^TDg},\qquad
B=\operatorname{diag}(m)-\frac{mm^T}{M_{\rm tot}}-V .
$$

In normierten Einheiten mit relativer Frequenz
eins ist die neue potentielle Hesse-Matrix
$V+(2\pi/T)^2(B-U)+\Omega_g^2U$.
Die zwei restlichen Balance-Richtungen
vollenden je eine ganze Periode. Auf der
Normalrichtung zur Ebene ist die Ableitung
der Taktzeit null. Ohne gemeinsamen
Schwerpunktdrift lautet der Flugblock

$$
F=\begin{pmatrix}
A & \sin(T)DVD-DUD/\Omega_g\\
-\sin(T)V+\Omega_g U & A^T
\end{pmatrix},
\qquad A=I+(\cos T-1)DV-DU .
$$

Die stabilitaetsrelevante Querkarte ist
$J_\perp=F\,\operatorname{diag}(C,C^{-T})$,
mit unveraenderter Schwerpunkt-Schreibkarte $C$.
Gesamtimpuls und Translationsrichtung sind
entkoppelt; Hinzufuegen der freien
Schwerpunktdrift aendert die inneren
Eigenwerte nicht.

In der mitgedrehten Ebene ist auf fester
Gesamtenergie $E$ die vom aktiven Rotor
bestimmte Zeit
$M_sL/\sqrt{2M_s[E-H_{\rm int}(D_{\rm w}Z)]}$,
mit $D_{\rm w}$ als kanonischem Write.
Der symplektische Nennreturn hat deshalb
im Ebenenblock exakt die Form

$$
J_\parallel(\chi)=J_\perp\otimes R_{-2\pi/5}
+\chi T^3 f_*\,h_*^T,\qquad
\chi=(M_sL^2)^{-1}.
$$

Hier ist $f_*$ das Hamilton-Vektorfeld der
vorbereiteten Lage im mitgedrehten Rahmen
und $h_*=\nabla_Z H_{\rm int}(D_{\rm w}Z_*)$.
Beide haengen vom vorgegebenen Radius und
der inneren Kopplung ab, nicht von $\chi$.
Die Energie des ungestoerten Rotors ist
$M_sL^2/(2T^2)$; damit hat der
Rang-eins-Term den Faktor $\chi T^3$.
Der zeitvariable Flug auf der
Energieflaeche ist symplektisch, da seine
Zeit nur von der inneren Energie der
geschriebenen Lage abhaengt (entsprechend
einem Hamiltonian als Funktion dieser
Energie). Ein Differenzentest benutzt
den realen Rotor-Return statt einer
von aussen vorgegebenen Zeit.

## 3. Ein Intervalltest fuer die gesamte Traegheitsspanne

Nach der ueblichen reziproken Reduktion
$u=\xi+\xi^{-1}$ fuer
[symplektische Karten](https://doi.org/10.1063/1.527544)
werden die exakten Symmetriefaktoren
herausgeteilt:

- Quer liefert Translation samt Impuls $u-2$;
  das Kipp-Paar der Grundbahn liefert $u-\beta$.
  Es bleibt als einfaches neutrales Paar
  im inneren Querraum enthalten.
- In der Ebene liefert Translation samt Impuls
  im rotierenden Rahmen $(u-\beta)^2$.
  Die gemeinsame Drehung und ihr
  Drehimpuls liefern $u-2$ und werden
  bei fixiertem Drehimpuls herausgenommen.

Das transversale kubische Restpolynom hat
genau je eine Wurzel in
$(-0.37,-0.34)$, $(0.37,0.40)$,
$(1.06,1.10)$. Die drei strikten
Vorzeichenwechsel werden mit Intervallen
gebildet; sie sind nicht aus einer
gerundeten Eigenliste abgelesen.

In der Ebene aendert sich die Determinante
wegen des Rang-eins-Terms **affin** in
$\chi$: In der multilinearen Expansion
verschwinden alle Terme mit mehr als einer
Spalte des Rang-eins-Anteils. Reduktion
und Abzug der gleichen Symmetriefaktoren
lassen die Affinitaet bestehen. Die
[Intervallkontrolle](../../tests/test_fifo_restored_pentagon.py)
prueft an $\chi=0$ und $\chi=1/16$
identische Vorzeichenwechsel in

$$
(-1.989,-1.975),\ (-1.76,-1.74),\ (-1.63,-1.60),\
(-1.28,-1.25),\ (1.74,1.78),\ (1.92,1.95),\ (1.975,1.994).
$$

An jedem Randpunkt gelten die gleichen
strikten Vorzeichen bei jeder Zwischenlage.
Alle sieben Wurzeln sind daher einfach
und innerhalb des offenen Intervalls
$(-2,2)$, fuer jede endliche positive
Rotortraegheit mit $M_sL^2\ge16$.
$\chi=0$ ist hier nur die algebraische
Grenze ohne Rueckwirkung, kein
physisch eingesetzter Rotor.
Die unter Abzug der Symmetrien
verbleibenden Eigenpaare liegen
somit auf dem Einheitskreis und
haben keine wachsenden Jordan-Anteile.
Das vollstaendige lineare Fuenf-Write-Potenzieren
ist auf diesem Raum beschraenkt.
Bei $\chi=1$ ist dagegen der reduzierte
Ebenenwert bei $u=2$ strikt negativ;
das monische Polynom besitzt eine
Wurzel $u>2$ und damit eine wachsende Mode.

## 4. Reichweite

Der [Referenzcode](../../experiments/current/reference/fifo_galilean_pentagon.py)
testet dieselben fuenf treuen, gleichfoermig bewegten
Writes. Vorzeichen und Rotorableitung werden separat
ueberprueft. Die Intervalle belegen eine sichere Spanne,
nicht die kleinste erforderliche Traegheit. Es wurde
keine Parametertrajektorie zum Stabilitaetstreffer
optimiert.

Die Galilei-kovariante Kinematik und die lineare
Stabilitaet sind erstmals gleichzeitig in dieser
Referenzreihe erfuellt. Nichtlinearer
Historienerhalt, stabile Paarkopplung und
native Knotenbildung werden dadurch noch
nicht belegt. Der naechste Vergleich ist
eine finite Stoerungs- oder Naheschaetzung
mit dieser schwerpunkterhaltenden Schreibkarte,
bevor der bisherige Paarversuch damit
ersetzt wird.
