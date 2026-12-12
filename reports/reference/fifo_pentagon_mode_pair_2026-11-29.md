# Wechselwirkung nur ueber zwei FIFO-Speichermoden

**Fortsetzung:** [Statische Quellen auf der ungestoerten Bahn](fifo_pentagon_source_2026-11-29.md).
Die [Fluktuations-Gegenprobe](fifo_kernel_fluctuation_range_2026-12-06.md)
testet, ob thermische oder Grundzustandsfluktuationen den fehlenden
Fernwirkungskanal ersetzen.

Stand: 2026-11-29. Fester Vergleich zum
[direkten Registerkanal](fifo_pentagon_pair_2026-11-29.md).
Kein nativer Lauf, keine Parametersuche, keine
Quanten- oder Gravitationsinterpretation.

**Ergebnis.** Ohne direkten Registeranzug regt A eine
anfangs ruhende Speichermode von B an. Bs
Schwerpunktkraft ist anfangs null; sein Impuls
setzt attraktiv in dritter Ordnung ein. Zwoelf
Writes behalten die diagnostisch rekonstruierte
Historie unter der vorab gesetzten Fehlergrenze.
Der Mechanismus ist kurzreichweitig und wirkt
nicht zwischen zwei exakt unangeregten
Referenzknoten.

## 1. Welcher Kanal aktiv ist

Wir entfernen den statischen Registerkernel.
Die einzig verbleibende Paarenergie ist

$$
U=\gamma G_\sigma(d)\,Q_A\cdot Q_B,\qquad
d=X_B-X_A,\qquad
G_\sigma(d)=\exp(-|d|^2/(2\sigma^2)).
$$

$Q_i=n_i^Tq_i$ ist die massennormierte Speichermode
aus vorhandenen Registern; $X_i$ ist der Schwerpunkt.
Das ist eine gesetzte reziproke Hamilton-Kopplung,
kein abgeleitetes Feld. Ein verwandtes
klassisches Antwortprinzip ist die gegenseitige
Anregung induzierter Dipole bei
[Thole (1981)](https://doi.org/10.1016/0301-0104(81)85176-2);
dort wird ein Dipoltensor verwendet, hier ein
skalarer Gaussfaktor und eine FIFO-Schreibkarte.
Unsere Rechnungen setzen keine Elektrodynamik voraus.

Wie im direkten Vergleich verwenden wir
$\sigma=1$, Startabstand eins, Zeitversatz
$1/4$ gegen $3/4$ und interne Modulation $k=1/8$.
Wir legen $\gamma=\Omega_g^2/8$ und
$Q_A(0)=10^{-3}\hat z$ fest; die zusaetzliche
Startenergie $6.6771\cdot10^{-6}$ stammt aus
As Rotor. Die Impulse und damit die gesamte
Schwerpunktbewegung bleiben bei der Preparation
unveraendert; der Gesamtdrehimpuls ebenfalls.
$Q_B,P_B^g$ und $P_A^g$ sind null. Gegenchecks entfernen
entweder nur $\gamma$ oder nur die Anfangsanregung.
Es gibt keinen fortlaufenden Impuls von aussen.

An den getrennten Writes bezahlt wieder nur
der schreibende Rotor $\Delta H_i+\Delta U$.
Im Flug wirken die Gradienten derselben Energie.
Die Modenenergie $E_i^g$ enthaelt die lokale
Selbstmodulation aus $H_i$, aber nicht das
gemeinsame $U$; die innere Gesamtenergie
$E_i^{\rm rel}$ enthaelt darueber hinaus alle
uebrigen inneren Moden und den Rotor.

## 2. Eine Anfangsaussage ohne Simulationsannahme

Mit $\Gamma=\gamma G_\sigma(d(0))$ und
$Q_0=Q_A(0)$ folgt direkt aus den Hamilton-Gleichungen

$$
\ddot Q_B(0)=-\Gamma Q_0,\qquad
F_B^{\rm cm}(0)=0,\qquad
F_B^{\rm cm}(t)=\frac{\gamma G_\sigma(d(t))}{\sigma^2}
(Q_A(t)\cdot Q_B(t))\,d(t).
$$

Die Mode reagiert also unmittelbar; der
Schwerpunkt reagiert in hoeherer Ordnung,
nicht erst nach einer endlichen Laufzeit.
Bis zum ersten Write gilt am Start

$$
Q_B(t)=-\tfrac12\Gamma Q_0t^2+O(t^4),\qquad
\Delta P_B^{\rm cm}(t)=
-\frac{\Gamma^2|Q_0|^2}{6\sigma^2}d(0)t^3+O(t^5).
$$

Der fuehrende Impuls zeigt zu A, unabhaengig vom
Vorzeichen von $\gamma$. Bs Modenenergie steigt
um $\tfrac12\Gamma^2|Q_0|^2t^2+O(t^4)$.
In derselben Ordnung sinkt $U$ um den gleichen
Betrag; As innere Energie aendert sich erst in
vierter Ordnung. Bs Modenenergie am Anfang ist
somit kein Eins-zu-eins-Energietransfer von A.
Zwei feste Flugzeiten $t=0.02,0.04$ pruefen
das Anfangsgesetz vor jedem Write. Fuer die
Modenenergie wird auch die Korrektur vierter
Ordnung aus den beiden anfaenglichen
Selbststeifigkeiten geprueft.

## 3. Zwoelf Writes mit getrennter Energiebilanz

Die Schwellen bleiben $0.004$ fuer Kopie und
Historie, $0.1T$ fuer Uhrenabstand und halbe
Startreserve fuer die Rotoren. Die historischen
Schwerpunkte werden als externe Diagnosedaten
gefuehrt; sie sind nicht im FIFO abgelegt.

| Fall | Writes | Max. Kopierfehler | Max. rekonstruierter Historienfehler | Max. $E_B^g$ an den Writes |
| --- | ---: | ---: | ---: | ---: |
| A angeregt, $\gamma=\Omega_g^2/8$ | 12 | $1.24\cdot10^{-3}$ | $1.26\cdot10^{-3}$ | $4.46\cdot10^{-8}$ |
| A angeregt, $\gamma=0$ | 12 | $1.22\cdot10^{-3}$ | $1.27\cdot10^{-3}$ | $<2\cdot10^{-23}$ |
| Kein Knoten angeregt, $\gamma=\Omega_g^2/8$ | 12 | $<5\cdot10^{-13}$ | $<5\cdot10^{-13}$ | $<2\cdot10^{-23}$ |

Am ersten Write von B ist bereits
$E_B^g=2.77\cdot10^{-8}$, waehrend
$\Delta E_B^{\rm rel}=-5.25\cdot10^{-9}$ ist:
Die Rotorbuchung laesst Moden- und Gesamtenergie
verschiedene Vorzeichen in der Bilanz haben.
Ueber alle zwoelf Writes ergibt sich

- Flugbeitraege zu $(\Delta E_A^{\rm rel},\Delta E_B^{\rm rel})$:
  $(-4.36,+2.74)\cdot10^{-8}$.
- Nach den Write-Buchungen:
  $(-1.23,+1.64)\cdot10^{-7}$,
  ausgeglichen fast vollstaendig von
  $\Delta U=-4.08\cdot10^{-8}$.
- Axialer Schwerpunktimpuls von A:
  $+6.90\cdot10^{-8}$ (B entgegengesetzt).
  Die gesamte Schwerpunktkinetik waechst
  nur um rund $1.7\cdot10^{-15}$.

Der maximale numerische Gesamtenergiefehler
liegt bei rund $1.3\cdot10^{-13}$. Impuls und
Drehimpuls sind separat kontrolliert. Das ist
ein endliches numerisches Fenster, kein
Stabilitaetsbeweis fuer das gekoppelte Paar.

## 4. Zwei Grenzen fuer die Gravitationsthese

1. **Kein universeller Quellterm.** Auf zwei exakten,
   unangeregten Nominalbahnen bleiben $Q_i=P_i^g=0$
   im Flug und an jedem Write. Trotz innerer
   Energie der Knoten und Rotoren verschwindet
   die Paarwechselwirkung identisch. Das ist
   eine Aussage ueber die exakte Loesung,
   nicht ueber ihre Stabilitaet gegen Stoerungen.
2. **Keine Newtonsche Fernwirkung aus dieser
   Paarenergie.** Fuer die gewaehlte positive
   Selbststeifigkeit ist der quadratische
   Modenteil nach unten durch
   $\lambda_*(|Q_A|^2+|Q_B|^2)/2$ beschraenkt
   mit $\lambda_*=\Omega_g^2-|\gamma|>0$.
   Bei festem Gesamtenergiebudget $E$ gilt
   daher $|Q_A||Q_B|\le E/\lambda_*$ und
   damit gleichmaessig fuer alle Phasen

   $$
   |F_B^{\rm cm}|\le
   \frac{|\gamma|E}{\lambda_*\sigma^2}
   |d|\,e^{-|d|^2/(2\sigma^2)} .
   $$

   Der Zweikoerperkanal kann bei fester Breite
   und Energie auch durch Phasenmittelung
   keinen $1/|d|^2$-Kraftschwanz liefern.
   Ein kollektiver, lokal propagierender
   Traeger waere eine andere Dynamik und
   muesste getrennt hergeleitet werden.

[Referenzcode](../../experiments/current/reference/fifo_pentagon_mode_pair.py)
und [feste Kontrollen](../../tests/test_fifo_pentagon_mode_pair.py).
