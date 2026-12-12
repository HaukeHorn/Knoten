# Ein autonom schwingender Kernel aus einem FIFO-Speichermodus

**Fortsetzung:** [Stabilitaetszertifikat bei $k=1/8$ und
Gegenprobe zur freien Phasenregel](fifo_internal_kernel_effective_stability_2026-11-29.md).

Stand: 2026-11-29. Kontrollmodell zum
[Galilei-Fuenfeck](fifo_restored_pentagon_2026-11-29.md).
Keine neue Koordinate, kein Zufallsstoss, kein nativer Lauf.

**Ergebnis.** Ein bereits vorhandener Speichermodus kann
die Kraft zwischen Kopf und Traeger reziprok modulieren.
Zwei Phasen mit gleicher Energie, gleichem Gesamtimpuls
und gleichem Drehimpuls aendern die Kopf-Traeger-Bewegung
unterschiedlich; ohne Kopplung verschwindet der Unterschied.
Die ungestoerte treue Bahn bleibt exakt erhalten und fuer
hinreichend kleine Kopplungen reduziert linear stabil.
Das zeigt weder eine Stabilisierung durch Zufall noch
einen stabilen Zyklus mit dauerhaft angeregtem Modus.

## 1. Woher die Modulation und ihre Energie kommen

Setze $D=\operatorname{diag}(1/m_i)$, $d=q_0-q_4$,
$m_d=(m_0^{-1}+m_4^{-1})^{-1}$, und normiere den
vorhandenen Speicher-Kovektor $g$ zu $n=g/\sqrt{g^TDg}$.
Seine kanonischen Vektorkoordinaten sind $Q=n^Tq$,
$P=n^TDp$. Sie sind im Massenprodukt zum
Kopf-Traeger-Abstand und zum Schwerpunkt orthogonal.
Zusaetzlich zur alten Energie $H_0$ setzen wir nur

$$
H=H_0+a(Q)G_\sigma(d),\qquad
a(Q)=\frac{k\Omega_g^2}{2}|Q|^2,\qquad
G_\sigma(d)=\exp(-|d|^2/(2\sigma^2)).
$$

Diese Kopplung ist **gesetzt**; die Amplitude liest aber
vorhandene Register statt einer neuen Zeitreihe. Es ist
der interne Kopf-Traeger-Kanal eines Speichers, kein
gemeinsames Feld mehrerer Knoten. Positive und negative
$k>-1$ sind moeglich. Das Vorzeichen ist im einzelnen
Versuch fest; die Amplitude braucht nicht zu wechseln.
Das gesamte Potential bleibt fuer $\sigma>0$ nach unten
beschraenkt, denn die quadratische Steifigkeit des
Modus ist $\Omega_g^2(1+kG_\sigma)>0$.

Im Flug ist nur das folgende Modenpaar gekoppelt:

$$
\ddot Q=-\Omega_g^2(1+kG_\sigma(d))Q,\qquad
\ddot d=-d-\frac{a(Q)}{m_d}\nabla G_\sigma(d).
$$

Die unabhaengigen Moden und der Schwerpunkt fliegen exakt
wie vorher. Bucht man die Kopplung beim Modus,
$E_g=(|P|^2+\Omega_g^2(1+kG_\sigma)|Q|^2)/2$,
dann gilt $\dot E_g=a\nabla G_\sigma\cdot\dot d$; die
relative Energie aendert sich um denselben Betrag mit
umgekehrtem Vorzeichen. Ueber den Write wird die
Aenderung von $H$ wie zuvor mit dem Rotorimpuls genau
verrechnet. Die Kontrollintegrationen im Flug sind
numerische DOP853-Loesungen, keine exakten oder
langfristig symplektischen Zeitdiskretisierungen.

## 2. Phasentest auf gleicher Energie

Bei festem $d$ und ein und derselben Raumrichtung $\hat u$
waehle

$$
Q=\frac{\sqrt{2E_g}\cos\phi}{\Omega_g\sqrt{1+kG_\sigma(d)}}\hat u,
\qquad
P=-\sqrt{2E_g}\sin\phi\,\hat u .
$$

Alle uebrigen Zustandsvariablen bleiben gleich. Das
vertauscht weder Impuls mit dem Schwerpunkt noch
Drehimpuls mit den uebrigen Moden: $Q\times P=0$ in
beiden 3D-Preparationen. Bei festem initialen $d,\dot d$
ist die Beschleunigungsdifferenz

$$
\Delta\ddot d=
-\frac{k E_g}{m_d(1+kG_\sigma(d))}
(\cos^2\phi_2-\cos^2\phi_1)\nabla G_\sigma(d).
$$

Sie ist fuer $d\ne0$, $kE_g\ne0$ und verschiedene
quadratische Phasenwerte nicht null. Das ist ein
lokaler analytischer Vergleich, unabhaengig vom Solver.
Die [Kontrollen](../../tests/test_fifo_internal_kernel_pentagon.py)
vergleichen bei $\sigma=1/25$ zwei Startphasen
$\pi/4$ und $\pi/4+0.01$, bei $E_g=0.001$, einmal
mit $k=0$ und einmal mit $k=1/8$. Nach $T/3$ Flug
unterscheiden sich die relativen Ortsvektoren im
gekoppelten Fall um mehr als $10^{-8}$ in normierten
Einheiten; im entkoppelten Fall bleibt der Unterschied
unter $2\cdot10^{-15}$. Im gekoppelten Fall aendert
sich die Modenenergie, im entkoppelten bleibt sie
konstant. Ein getrennter aktiver Write prueft, dass
die veraenderte Flugzeit aus der Rotorbuchung folgt
und die Galilei-Verschiebung erhalten bleibt.
Es gibt hier keine erneuten Phasenziehungen im Lauf.

## 3. Was mit der nominellen Bahn passiert

Auf der vorbereiteten Bahn gilt $Q=P=0$ vor und nach
jeder Schreibgrenze und im ganzen Flug. Der Zusatz
und sein Gradient verschwinden dort fuer jedes $k$.
Schreibtreue, Rotorlauf und Fuenfeck sind exakt dieselben.
Die **zweite** Ableitung muss aber beruecksichtigt
werden: Fuer die lineare Return-Karte ersetzt im Flug

$$
\delta\ddot Q+\Omega_g^2[1+kG_\sigma(d_*(t))]\delta Q=0
$$

die fruehere freie Mode. Dass eine inaktive Mode bei
Kopplung eine Hill-Gleichung erfuellt, ist aus der
[autoparametrischen Literatur](https://doi.org/10.1002/zamm.200410159)
bekannt. Hier muss ihre Fundamentalmatrix noch mit der
kanonischen FIFO-Schreibkarte, der Rotor-Rueckwirkung
und der gemeinsamen Drehung zusammengesetzt werden.
Die Rotorableitung auf der Bahn bleibt unveraendert,
weil der Zusatz dort weder Energie noch Gradient hat.

Fuer Radius $1/25$ und $M_sL^2=16$ kann man den
Schwerpunkt sowie den bei $L_z\in(-0.0080,-0.0079)$
festen Drehimpuls und seine Rotationssymmetrie
reduzieren. Das Drehimpulsintervall wird an der
[exakten Intervall-Preparation](../../tests/test_fifo_restored_pentagon.py)
geprueft. Auf der festen Energieflaeche ist der
reduzierte Return reell und symplektisch. Der Flug
und sein Differential haengen glatt von $k$ ab;
der Nenn-Write hat positive Rotorreserve.
Bei $k=0$ liegen alle zehn reduzierten Paare einfach
auf dem Einheitskreis, weg von $\pm1$ und voneinander
getrennt. In einer hinreichend kleinen Umgebung
bleiben sie dort: Zu einer Wurzel $\xi$ liegt auch
$1/\bar\xi$ in ihrer naeheren Umgebung. Dort gibt es
aber nur eine einfache Wurzel. Das ist ein
Existenzbeweis fuer ein offenes Kopplungsintervall,
keine numerische Schranke und keine Zertifizierung
fuer $k=1/8$.

## 4. Entscheidender offener Vergleich

Im [Referenzcode](../../experiments/current/reference/fifo_internal_kernel_pentagon.py)
ist die Schwingung vollstaendig deterministisch.
Ein freier linear polarisierter Modus dreht im
Nennflug um $\Omega_gT=3\pi/2$. Fuer den zu
$|Q|^2$ proportionalen Modulationsfaktor tauscht
das bei einer Abtastung nach $T$ genau
$\cos^2\phi$ gegen $\sin^2\phi$; die Abweichung vom
Mittelwert wechselt also das Vorzeichen. Das ist
eine Ein-Flug-Identitaet der ungekoppelten Mode.
Bei $k=0$ ist die tatsaechliche Kernelamplitude null;
bei $k\ne0$ bilden Kopplung, Writes und Rotor erst
die volle Zeitreihe. Fuer diese Reihe ist eine
negative Ein-Schritt-Korrelation nicht nachgewiesen.

Eine kleine Phasendifferenz bei gleicher Energie
ist nicht gleichbedeutend mit dauerhaftem Rauschen.
Der naechste Test fuer Stabilisierung ist eine
zertifizierte Kopplungsstaerke und danach eine endliche
Stoerungsdiagnose an den Writes (Kopierfehler und
rekonstruierte Historie, nicht nur Energie).
Ein stochastischer Vergleich muesste getrennt
definieren, wie die Phasenvariation zustande kommt,
und dieselben Erhaltungsgroessen respektieren.
