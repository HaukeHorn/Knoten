# Reziproke Arbeit und Historienerhalt beim Galilei-FIFO-Paar

**Fortsetzung:** [Paarvergleich ohne direkten Registeranzug](fifo_pentagon_mode_pair_2026-11-29.md).

Stand: 2026-11-29. Zwei vorbereitete
[Fuenfecke mit internem Kernel](fifo_internal_kernel_effective_stability_2026-11-29.md).
Festes Referenzfenster, keine Parametersuche und
keine native Zieltrajektorie.

**Ergebnis.** Beide Speicher erreichen sechs Writes
je Knoten mit rekonstruierter Historie und deutlich
getrennten Uhren. Nach Abzug ihrer Schwerpunktenergien
gewinnt einer Energie und der andere verliert sie.
Der Effekt bleibt praktisch gleich, wenn man die
interne Kernelmodulation abschaltet. Er ist damit
kein Nachweis, dass die interne Schwingung die
Wechselwirkung hervorbringt oder stabilisiert.

## 1. Was gleich bleibt und was geaendert wurde

Wir uebernehmen aus dem
[Sechseck-Vergleich](fifo_hexagon_pair_window_2026-11-29.md)
Radius $0.04$, axialen Abstand eins,
Rotorphasen $1/4$ und $3/4$, Gaussbreite eins sowie
den attraktiven gemeinsamen Registerkernel

$$
U=\frac{g}{9}\sum_{j,l=0}^2
\exp(-|y_{A,j}-y_{B,l}|^2/2),\qquad g=-0.01 .
$$

Neu sind die schwerpunkterhaltende Schreibkarte,
die ungleichen Registermassen und die stabilisierte
Fuenfeckdynamik mit $k=1/8$ und Rotortraegheit 16.
Die beiden Kontrollen setzen ausschliesslich
$g=0$ bzw. $k=0$; keine Neupraeparation und
keine Abtastung weiterer Kopplungen.
Vor dem Start stammen die Kopfpositionen aus
der exakten isolierten Vorgeschichte und werden
unabhaengig von den Registerwerten berechnet.

Bei getrennten Rotorereignissen gilt am Write
$\Delta E_{{\rm rotor},i}=-\Delta H_i-\Delta U$.
Die Uhr des anderen Knotens springt nicht.
Das ist die Energieanpassung eines
Hamiltonschen Schnitts, vgl. [Tao und Jin](https://arxiv.org/abs/2101.11018);
die konkrete Registerkarte wird hier separat
gesetzt. Das Paarmodell loest keine gleichzeitigen
Writes, Reflexion oder Streifen. Im Flug integriert
DOP853 die Gradienten derselben Energie, die am
Schnitt gebucht wird. Der Integrationsfehler ist
numerisch kontrolliert, nicht per Intervall bewiesen.

Abbruch wie zuvor nach hoechstens zwoelf Writes,
bei Schnittabstand unter $0.1T$, Rotorreserve unter
der Haelfte der Anfangsenergie oder Kopier- oder
Historienfehler ueber $0.004$. Die gelesene
Position ist
$\hat x(t_j)=y_j(t)-X_i(t)+X_i(t_j)$, mit dem
Schwerpunkt $X_i$ des **jeweiligen** Knotens.
Sie wird mit dem tatsaechlich beim alten Write
beobachteten Kopf verglichen. Die alten
Schwerpunkte sind externe Diagnosedaten, keine
zusaetzlich vom FIFO gespeicherten Zeitmarken.
Die Fehler sind bei einem gemeinsamen Galilei-Boost
unveraendert; der rohe Laborvergleich ist es nicht.

## 2. Beobachtung im festen Fenster

| Kopplung | Writes | Max. Kopierfehler | Max. gelesener Historienfehler | $\Delta E_A^{\rm rel}$ | $\Delta E_B^{\rm rel}$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| $g=-0.01,\ k=1/8$ | 12 | $6.70\cdot10^{-4}$ | $5.13\cdot10^{-4}$ | $+4.6015\cdot10^{-5}$ | $-4.0743\cdot10^{-5}$ |
| $g=0,\ k=1/8$ | 12 | $<5\cdot10^{-13}$ | $<5\cdot10^{-13}$ | $\approx0$ | $\approx0$ |
| $g=-0.01,\ k=0$ | 12 | $6.72\cdot10^{-4}$ | $5.04\cdot10^{-4}$ | $+4.5995\cdot10^{-5}$ | $-4.0726\cdot10^{-5}$ |

Im ersten Fall ist der kleinste Schnittabstand
$0.64537$, die kleinste Rotorreserve $4.80167$,
der axiale Impulszuwachs von A $0.04479$.
Gesamtenergie, Gesamtimpuls und Gesamtdrehimpuls
bleiben numerisch bis $1.2\cdot10^{-13}$,
$1.5\cdot10^{-14}$ bzw. $2.5\cdot10^{-14}$
in den normierten Einheiten erhalten.
Die rohe Laborposition weicht beim letzten
Write um $0.0460$ ab: Hier verraet der Rohwert
vor allem Schwerpunktbewegung, nicht den Verlust
der Materialhistorie. Da bei der neuen Rechnung
auch Karte, Einzelmodell und Beobachterdefinition
wechseln, isoliert der Vergleich zum Sechseck
nicht die Ursache seines frueheren Abbruchs.

## 3. Was hier Energie austauscht

Definiere die innere Energie eines Knotens
einschliesslich Uhr, aber ohne Schwerpunktkinetik:

$$
E_i^{\rm rel}=H_i+\frac{\pi_i^2}{2M_s}
-\frac{|P_i|^2}{2M_i},
\qquad
\dot E_i^{\rm rel}=\sum_a F^{\rm cross}_{i,a}\cdot
(\dot q_{i,a}-\dot X_i)
$$

im Flug. Am Write springt sie um $-\Delta U$,
da die Karte den einzelnen Schwerpunktimpuls
erhaelt. Wir verfolgen Flug und Write getrennt
und teilen die gemeinsame Potentialenergie
nicht kuenstlich einem Knoten zu.
Am Ende des ersten Falls ist der kumulierte
reine Flugbeitrag $(+5.8728,-5.0937)\cdot10^{-5}$.
Die Gesamtbilanz lautet
$\Delta U\simeq-7.31068\cdot10^{-4}$,
$\Delta K_{\rm cm}\simeq+7.25796\cdot10^{-4}$
und $\Delta(E_A^{\rm rel}+E_B^{\rm rel})
\simeq+5.27146\cdot10^{-6}$.
Das ist **kein** reiner Eins-zu-eins-Transfer
zwischen den beiden inneren Energien.
Die gegenlaeufigen Fluessse bestehen aber
bereits im Flug und sind kein Artefakt der
Uhrenbuchung oder der Schwerpunkte.

## 4. Naechste unterscheidende Kopplung

Der statische Registerkernel reicht hier aus.
Ein Test ausschliesslich ueber die internen Moden
sollte deshalb den direkten Registerkanal entfernen.
Ein Term proportional zu $|Q_A|^2|Q_B|^2$ ist
dafuer als Startmechanismus zu schwach: Wenn B
auf seiner exakten Bahn mit $Q_B=P_B=0$ liegt,
verschwinden Term und Kraefte, auch bei
angeregtem A. Er kann B im idealen Zustand
nicht aus der Ruhe anregen.

Ein bilinearer Vergleich
$U_{\rm mod}=\gamma G(X_A-X_B)\,Q_A\cdot Q_B$
haette dagegen eine klare Vorhersage:
Zwei dunkle Moden bleiben ungekoppelt. Ist nur A
angeregt, bekommt B sofort eine interne Kraft,
aber anfaenglich noch keine Schwerpunktkraft.
Damit laesst sich der Modentransfer vom
statischen Registeranzug trennen. Dieser Ansatz
waere weiterhin eine gesetzte Hamilton-Kopplung,
kein abgeleitetes Feld. Das Paarfenster oben
belegt weder Bindung noch Streuung noch eine
unbeschraenkte Lebensdauer.

[Code](../../experiments/current/reference/fifo_pentagon_pair.py)
und [Kontrollen](../../tests/test_fifo_pentagon_pair.py).
