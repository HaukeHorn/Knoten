# Ein schwingender Antwortkernel ist noch kein aktiver Traeger

Stand: 2026-12-11. Klassische Vergleichsrechnungen, keine Auswahl
einer neuen Grunddynamik, keine Simulation.

Der [monotone Altersspeicher](distributed_fifo_gradient_limit_2026-12-11.md)
schliesst wiederkehrende skalare Dichteprofile aus. Der folgende
Vergleich prueft den Einwand, ob ein vorzeichenwechselnder Kernel
die Grenze auf physikalisch passive Weise umgehen kann. Ein
reziprok gekoppelter harmonischer Speicher liefert tatsaechlich
einen schwingenden Kernel. Die Dichte bleibt aber dissipativ:
Weder eine wiederkehrende Dichtebewegung noch eine wachsende
oszillatorische Dichtemode folgt daraus. Ein formal eingesetzter
signierter Kernel kann die zweite Grenze verletzen; damit ist
seine Energiebuchung noch nicht erledigt.

## Ein passiver schwingender Vergleich

Sei $S$ eine selbstadjungierte Gaussfaltung und $q(t,x)$
ein Vektor lokaler harmonischer Koordinaten. Die konstanten
Matrizen $M,K$ sind symmetrisch positiv definit,
$\Gamma$ ist symmetrisch positiv semidefinit, $c$ ist reell.
Mit fester Dichte-Diffusion $D>0$ und festem $g>0$ setze

$$
\partial_t\rho=\nabla\cdot(\rho\nabla\mu),\qquad
\mu=D\log\rho-g S(c^{\mathsf T}q),\qquad
M q_{tt}+\Gamma q_t+Kq=g c S\rho .
$$

Bei gleichen Kopplungen in beiden Gleichungen ist

$$
\mathcal F=D\int\rho\log\rho\,dx
+\tfrac12\int(q_t^{\mathsf T}Mq_t+q^{\mathsf T}Kq)\,dx
-g\int \rho S(c^{\mathsf T}q)\,dx ,
\qquad
\dot{\mathcal F}=-\int \rho|\nabla\mu|^2\,dx
                -\int q_t^{\mathsf T}\Gamma q_t\,dx .
$$

Diese Identitaet gilt fuer regulaere positive Loesungen mit
endlicher Bilanz und ohne Randarbeit. Insbesondere entsteht
im gekoppelten Vergleich keine externe Parameterarbeit.
Sie ist eine Dissipationsbilanz, keine thermische Herleitung
des Diffusionsparameters.
Eliminieren von $q$ gibt eine retardierte Antwort und einen
von den Speicheranfangsdaten bestimmten freien Anteil. Fuer
einen ungedaempften normierten Einzeloszillator mit Frequenz
$\nu>0$ ist der retardierte Zeitkernel
$\sin(\nu t)/\nu$ fuer $t>0$. Das Vorzeichen wechselt, ohne
die Dissipationsidentitaet zu verletzen. Zur
Oszillatorelimination als Methode siehe
[Zwanzig](https://doi.org/10.1007/BF01008729); der
[diskrete Kernelvergleich](fifo_kernel_oscillator_energy_2026-11-24.md)
hatte daneben einen offenen Arbeitsterm beim nativen Write.

Bei Wiederkehr des vollen Zustands muss die Dichtedissipation
verschwinden. Das gilt auch bei Wiederkehr bis auf eine gemeinsame
raeumliche Isometrie. Daher ist $\partial_t\rho=0$. Ungedaempfte
Schwingungen, die in der Dichte keinen Fluss erzeugen, sind damit
nicht ausgeschlossen. Ein stationaerer voller Zustand hat
$q=gK^{-1}c S\rho$; das effektive Potential in $\mu$ ist dann
eine beschraenkte Gaussfaltung einer Dichte endlicher Masse.
Auf dem offenen Raum scheitert die zugehoerige
Gibbs-Verteilung an der Normalisierung, wie im Altersvergleich.

## Welche Instabilitaet zuerst auftreten kann

Linearisiere um eine homogene Dichte auf einem Torus und
waehle eine nichtkonstante Fouriermode. Nach Skalierung der
Dichteamplitude $r$ haben ihre Modengleichungen die Form

$$
(s+a)r=\sqrt b\,c^{\mathsf T}q,\qquad
(s^2 M+s\Gamma+K)q=\sqrt b\,c r ,
\qquad a=D|k|^2>0,\quad b>0.
$$

Setze $s=x+iy$ mit $x\ge0$. Multipliziere die zweite
Gleichung mit $q^\dagger$ und die konjugierte erste mit $r$.
Die Imaginaerteile geben

$$
y\left(2x\,q^\dagger Mq+q^\dagger\Gamma q+|r|^2\right)=0 .
$$

Eine Mode mit $r\ne0$ kann in der geschlossenen rechten
Halbebene also nur reell sein. Ein Hopf-Uebergang der Dichte
ist ausgeschlossen; freie dunkle Oszillatoren sind kein
Gegenbeispiel. Fuer reelles $s\ge0$ lautet die Bedingung
$s+a=b\,c^{\mathsf T}(s^2M+s\Gamma+K)^{-1}c$.
Rechts steht eine nicht wachsende, gegen null gehende
Funktion. Die Schwelle liegt daher genau bei
$a=b\,c^{\mathsf T}K^{-1}c$ und ist statisch.

## Gegenkontrolle: gleiche statische Nullantwort, andere Dynamik

Setze stattdessen **nur als Antwortvorschrift**
$H(s)=\beta s/[(s+\gamma_1)(s+\gamma_2)]$ mit
$\beta>0$ und $0<\gamma_1<\gamma_2$. Dies ist eine signierte Differenz
zweier exponentieller Altersgewichte mit $H(0)=0$.
Fuer $s+a=bH(s)$ lautet das Polynom

$$
s^3+A s^2+B s+C=0,\qquad
A=a+\gamma_1+\gamma_2,\quad C=a\gamma_1\gamma_2,\quad
B=a(\gamma_1+\gamma_2)+\gamma_1\gamma_2-b\beta .
$$

Bei $B=C/A$ faktorisiert es als
$(s+A)(s^2+C/A)$. Das Paar bei
$s=\pm i\sqrt{C/A}$ wandert beim Erhoehen von $b\beta$
in die rechte Halbebene: Seine Wurzelableitung ist
$1/[2(A+s)]$ und hat dort positiven Realteil.
Fuer $a=\gamma_1=1$, $\gamma_2=2$ liegt die Schwelle bei
$b\beta=9/2$ und $s=\pm i/\sqrt2$.
Das zeigt einen linearen oszillatorischen Uebergang trotz
unveraenderter statischer Nullantwort, keinen stabilen
nichtlinearen Umlauf. Eine nichttriviale reziproke
Koordinatenkopplung der obigen Art kann diese Antwort nicht
realisieren, denn ihre statische Antwort ist
$c^{\mathsf T}K^{-1}c>0$. Andere Kopplungen, Zwaenge und
Energiebilanzen werden dadurch nicht ausgeschlossen.

**Konsequenz.** Die Frage ist nicht nur, ob der Zeitkernel
schwingt, sondern welche Variable reversibel weiterentwickelt
wird und wie sie mit den Traegern Arbeit austauscht. Ein
passiver Hilfsoszillator am weiterhin relaxierenden
Skalarkanal traegt keine dauerhafte Dichtebewegung. Ein
vorgegebener Kernel kann sichtbare Oszillationen erzeugen,
aber ersetzt den Nachweis der Rueckwirkung und Bilanz nicht.
Keine Aussage ueber den nativen Ein-Schreiber-FIFO oder
die Herleitung einer Quanten- oder Gravitationsdynamik.
