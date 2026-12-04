# NB 1: Deeltjesmodel


Computer simulaties zijn een belangrijk onderdeel bij natuurkundig onderzoek: wat we niet in het lab kunnen doen, of waar we niet goed aan kunnen meten, kunnen we alsnog bestuderen dankzij simulaties. In deze module leggen we de basis voor natuurkundige computer simulaties en maken we de eerste stappen in ons deeltjes model.

De basis van een goede computer simulatie ligt, net als bij het oplossen van een natuurkundig probleem in een gedegen systematische aanpak. Deze begint vaak met:
1. Het maken van een tekening van de situatie
2. Het noteren van de werkformules
3. Het aangeven van richtingen en noteren van variabelen. 

```{exercise}
Als startopdracht modelleren we twee fietsers. Doorloop de bovenstaande drie stappen. 
```




**Tekening:** zie schets hieronder/bijgevoegd. Beide fietsers starten in $x = 0$ en bewegen naar rechts (positieve richting). Fietser 1 heeft alleen een snelheidspijl $\vec{v}$, fietser 2 heeft een snelheidspijl $\vec{v}$ én een versnellingspijl $\vec{a}$ in de bewegingsrichting.


**Fietser 1** (eenparige beweging, $a = 0$):

$$x_1(t) = x_0 + v\,t$$

**Fietser 2** (eenparig versnelde beweging):

$$v_2(t) = v_0 + a\,t$$

$$x_2(t) = x_0 + v_0\,t + \tfrac{1}{2}\,a\,t^2$$

**Werkformules voor de simulatie** (stapjes $\Delta t$):

$$x_{i+1} = x_i + v_i\,\Delta t$$

$$v_{i+1} = v_i + a\,\Delta t$$

Voor fietser 1 geldt $a = 0$, dus $v_{i+1} = v_i$.


**Variabelen en richting**

De positieve richting is naar rechts (de rijrichting van beide fietsers). Beide fietsers starten op $x_0 = 0$ m.

| Symbool | Betekenis | Eenheid |
|---|---|---|
| $t$ | tijd | s |
| $\Delta t$ | tijdstap van de simulatie | s |
| $N$ | aantal tijdstappen | – |
| $i$ | nummer van de stap ($0 \dots N$) | – |
| $x_i$ | positie in stap $i$ | m |
| $v_i$ | snelheid in stap $i$ | m/s |
| $v_0$ | beginsnelheid | m/s |
| $a$ | versnelling (fietser 1: $a = 0$) | m/s² |


## Numerieke modellen
Om een simulatie te maken, splitsen we het volledige proces op in kleine stappen met een vaste (tijd)interval, zoals in onderstaande figuur. Elk stapje krijgt een nummer, van $0$ tot $N$. We gebruiken de letter $i$ om naar een specifieke stap te verwijzen.

De gegevens in stap $i$ worden gebruikt om de waarden in stap $i+1$ te berekenen, bijvoorbeeld:

$$x_{i+1} = x_i + v_i\cdot\Delta t$$

```{figure} ../figures/interval.jpg
:width: 50%

Het gehele proces wordt opgebroken in kleine stukken: tijdsdiscretisatie.
```
Wellicht heb je bovenstaande al eens gezien met het programma Coach. Anders dan bij Coach moeten we expliciet de waarden opslaan in een array. Omdat het steeds aanmaken van een nieuwe cel in een array veel rekentijd kost, is het handiger om eerst arrays te maken met waarde 0.

We nemen als voorbeeld twee fietsers, waarbij de fietser 1 een eenparige beweging uitvoert en fietser 2 een eenparig versnelde beweging:

```python
import numpy as np
import matplotlib.pyplot as plt

# Beginwaarden
dt = 0.25                  #s
t_e = 10                   #s
N = int(t_e/dt)+1
t = np.arange(0,t_e+dt,dt) #s

# fietser 1
x_1 = np.zeros(N)          #m     maakt array van lengte N met alleen maar waarde 0.
v_1 = 5                    #m/s

# fietser 2
x_2 = np.zeros(N)          #m     
v_2 = np.zeros(N)          #m/s     
a_2 = .5                   #m/s^2     

# Uitvoeren van de simulatie
for i in range(0,N-1):
    x_1[i+1] = x_1[i] + v_1*dt
    
    x_2[i+1] = x_2[i] + v_2[i]*dt
    v_2[i+1] = v_2[i] + a_2*dt

# Plotten van de gegevens.    
plt.figure()

plt.xlabel('$t$(s)')
plt.ylabel('$x$(m)')

plt.plot(t,x_1,'r.', markersize=1, label='fietser 1')
plt.plot(t,x_2,'b.', markersize=1, label='fietser 2')
plt.legend()

plt.show()

print("dt =", dt, "s")
print("Afgelegde weg fietser 1:", x_1[-1], "m")
print("Afgelegde weg fietser 2:", x_2[-1], "m  (exact: 0.5*a*t^2 =", 0.5*a_2*t_e**2, "m)")


```

Wat op zou kunnen vallen is dat de snelheid in een cel constant gehouden wordt ($x_i = v_i\cdot\Delta t$), terwijl de snelheid tijdens het tijdsinterval $\Delta t$ toeneemt. De oplossing is dus een benadering van de exacte oplossing, maar door deze methode (Euler explicit forward), moeten we wel voorzichtig zijn met de grootte van het tijdsinterval.

```{exercise}
Maak het tijdsinterval $dt$ groter en vergelijk de afgelegde weg in de tien seconde. Wat gebeurt er met de afgelegde weg als we $dt$ groter maken? Is dat logisch vanuit gezien de natuurkunde? En gezien de methode van discretisatie? Leg uit.
```


**Resultaten** (na $t = 10$ s, exact voor fietser 2: $x = \tfrac12 a t^2 = 25$ m)

| $dt$ (s) | Fietser 1 (m) | Fietser 2 (m) |
|---|---|---|
| 0.25 | 50 | 24.375 |
| 1 | 50 | 22.5 |
| 2 | 50 | 20 |

**Fietser 1** verandert niet: zijn snelheid is constant, dus binnen elk tijdstapje is $v\,\Delta t$ precies de afgelegde weg. De methode is hier exact.

**Fietser 2** komt steeds te kort uit, en meer naarmate $dt$ groter is. De code gebruikt voor een heel stapje de snelheid aan het *begin* van dat stapje ($x_{i+1} = x_i + v_i\,\Delta t$), terwijl de fietser tijdens het stapje juist sneller gaat. Elke stap wordt dus te weinig afstand meegerekend.

Natuurkundig is dit niet logisch: de echte afgelegde weg hangt niet af van onze rekenstap. Het is een fout van de methode (Euler forward). Voor deze situatie geldt $x_N = \tfrac12 a\, t\,(t - \Delta t)$, dus de fout is $\tfrac12 a\, t\, \Delta t$: evenredig met $\Delta t$. Hoe kleiner $\Delta t$, hoe dichter we bij de exacte 25 m komen (maar hoe meer rekenstappen nodig).


<!-- Jouw antwoord hier  -->

```python
%reset -f  #clears memory as we don't need it further down 
```

## Naar een deeltjesmodel
In Q2 werken we aan een deeltjes model. Dat model bestaat uiteindelijk uit een stuk of 100 deeltjes die in een afgesloten volume bewegen. Om voor elk deeltje apart de eigenschappen te bepalen, wordt enorm veel code. Omdat de deeltjes dezelfde eigenschappen hebben (massa, radius, snelheid, positie) kunnen we gebruik maken van classes.

Een *class* is een blauwdruk voor het creëren van objecten (zoals deeltjes, atomen, planeten, auto's, studenten... noem maar op!). Het stelt je in staat om data (zoals positie, massa) en gedrag (zoals bewegen, botsen) te bundelen tot één overzichtelijk geheel. Precies wat we nodig hebben. Laten we de anatomie van een deeltje creëren.

```python
# Definieer een class voor een deeltje. 
# Een class beschrijft alleen het type eigenschappen dat een ding heeft, bijvoorbeeld: in de beschrijving van de class zeg je:
# - een deeltje heeft een positie.
# - een deeltje heeft een functie die, wanneer aangeroepen, de positie van dat deeltje bijwerkt.
# Merk op dat de class zelf geen deeltje is! 
# Een object dat tot een bepaalde class behoort, wordt een instant van die class genoemd. 
# Je kunt meerdere instants van een class hebben.

class ParticleClass:
    def __init__(self, m, v, r, R):
        self.m = m                         # massa van het deeltje
        self.v = np.array(v, dtype=float)  # snelheids vector
        self.r = np.array(r, dtype=float)  # positie vector
        self.R = np.array(R, dtype=float)  # radius van het deeltje

    def update_position(self,dt):
        """Werk de positie van het deeltje bij op basis van zijn snelheid en tijdstap dt."""
        self.r += self.v * dt

print(ParticleClass)
```

We hebben alleen de class aangemaakt, maar nog niet een object zelf. Dat moeten we dus nog doen. 

We hebben ook met onze class de mogelijkheid gemaakt om een nieuwe positie uit te rekenen: de volgende positie is de huidige positie + de snelheid maal de tijdstap, ofwel: 

$$ x_{n+1}=x_n + v\cdot\Delta t $$

Laten we nu een ook echt een deeltje creëren en kijken wat we ermee kunnen doen.

```python
# een enkel deeltje:
this_particle = ParticleClass(m=1.0, v=[5.0, 0], r=[0.0, 0.0], R=1.0)
print(this_particle)
```

```python
%whos
```

Nu we een object hebben, laten we eens kijken of we de eigenschappen van het object kunnen opvragen:

```python
print("Massa van het deeltje " + str(this_particle.m) + " kg")
print("Huidige positie is " + str(this_particle.r))

# oproepen van de functie 'update_position' met dt = 1.0 seconde
this_particle.update_position(1.0)
print("Nieuwe positie " + str(this_particle.r))
```

Let op! Run je bovenstaande cell opnieuw, dan zal de positie ook steeds veranderen!

Laten we nog een deeltje maken om te laten zien dat het aanroepen van update op het ene deeltje geen invloed heeft op het andere deeltje: het zijn onafhankelijke objecten!

```python
that_particle = ParticleClass(m=1.0, v=[2.0, 0], r=[5.0, 0.0],R=1.0)
```

```python
print("Huidige positie van this_particle " + str(this_particle.r))
print("Huidige position van that_particle " + str(that_particle.r))

# oproepen van de functie 'update_position' met dt = 2.0 seconde
that_particle.update_position(2.0)
print("Nieuwe positie van this_particle " + str(this_particle.r))
print("Nieuwe positie van that_particle " + str(that_particle.r))
```

We kunnen ook een array van objecten maken.
Dat zou eenvoudig moeten kunnen als het gaat om dezelfde deeltjes (zelfde massa, snelheid, maar andere startpositie). 

```python
particle_array = []

for start_x in range(4):
    particle_array.append(ParticleClass(m=1.0, v=[2.0, 0], r=[start_x, 0.0],R=1.0))

print("Hoe het array eruit ziet volgens python: " + str(particle_array))
print("Hoe een element van het array eruit ziet volgens python: " + str(particle_array[0]))
print("Hoe een eigenschap (in dit geval: 'r') van het element van het array eruit ziet volgens python: " + str(particle_array[0].r))
```

```{exercise} Voorspel
:label: ex-intro-1

Gegeven bovenstaande particles die je hebt aangemaakt, hoe zien de posities er dan uit van die deeltjes?
Voorspel en controleer vervolgens met onderstaande code.
```

**Voorspelling:** de vier deeltjes zijn gemaakt met startposities $x = 0, 1, 2, 3$ en $y = 0$. Ze zijn nog niet bewogen, dus we verwachten vier punten op één rij op de $x$-as: $(0,0)$, $(1,0)$, $(2,0)$ en $(3,0)$. De plot hieronder bevestigt dat.

```python
import numpy as np
import matplotlib.pyplot as plt

plt.figure()
for particle in particle_array:
    plt.plot(particle.r[0],particle.r[1],'k.')
plt.show()

```

Wat eerder op moet zijn gevallen, en wat hierboven ook weer duidelijk wordt is dat de positie een 2D vector is.
We kunnen dus onafhankelijk in de $x$ en $y$ richting bewegen!

Door gebruik te maken van een array waarin alle deeltjes zijn opgeslagen, kun je voor elk deeltje dezelfde bewerking uitvoeren, bijvoorbeeld allemaal een stukje updaten in de tijd!
Hierbij kan je mooi gebruik maken van hoe Python loops maakt: als je één voor één de verschillende elementen van array af wilt gaan en daar dezelfde bewerking op doen, gaat dat zo:

```python
for particle, particle_object in enumerate(particle_array):
    print("Deeltje " + str(particle) + ", huidige positie: " + str(particle_object.r))
    print("oproepen van de functie 'update_position' met dt = 1.0 second ")
    particle_object.update_position(1.0)
    print("Volgende positie " + str(particle_object.r))
    if particle < len(particle_array) - 1:
        print("Naar het volgende deeltje \n")
    
```

Let op! In bovenstaande code maken we handig gebruik van twee programmeerconcepten.
`enumerate` hangt een nummer (counter) aan elk item in de array. Zo kun je bijhouden met welk deeltje je bezig bent. 

Omdat onze code steeds aan het eind aangeeft dat het naar het volgende deeltje gaat, moet die code alleen stoppen bij het laatste deeltje.
We hebben hier gebruik gemaakt van het `if` statement.
Deze manier van werken is misschien niet heel efficient - het kost rekentijd - maar kan enorm helpen bij debuggen van code: je ziet snel welke tekst wel en welke tekst niet geprint wordt.



```{exercise}
:label: intro-ex-2
Maak 10 deeltjes, elk startend op (een andere positie op) de x-as. Elk deeltje heeft een eigen random snelheid tussen de -5 en +5.
Update de positie en plot de positie van elk deeltje. 

En als je wilt gaan voor een uitdaging: 
- plot in dezelfde figuur de begin en eindpositie van elk deeltje
- maak gebruik van een kleine verticale snelheid om het verschil te kunnen zien.
- hoe zou je elk deeltje een andere kleur kunnen geven in de plot zodat ze ook echt traceerbaar zijn?
```

```python
# 10 deeltjes op de x-as, elk met een random snelheid tussen -5 en +5 m/s
N_deeltjes = 10
dt_stap = 1.0                      # tijdstap voor de update (s)

deeltjes = []
for k in range(N_deeltjes):
    vx = np.random.uniform(-5, 5)  # random horizontale snelheid
    vy = 0.3                       # kleine verticale snelheid, zodat je begin en eind uit elkaar ziet
    deeltjes.append(ParticleClass(m=1.0, v=[vx, vy], r=[k, 0.0], R=1.0))

beginposities = [deeltje.r.copy() for deeltje in deeltjes]   # .copy(): anders verandert de beginpositie mee!

for deeltje in deeltjes:
    deeltje.update_position(dt_stap)

# Plotten: open rondje = begin, dicht rondje = eind, elk deeltje een eigen kleur
kleuren = plt.cm.tab10(np.arange(N_deeltjes))
plt.figure()
for k, (deeltje, r_begin) in enumerate(zip(deeltjes, beginposities)):
    plt.plot(r_begin[0], r_begin[1], 'o', color=kleuren[k], mfc='none')
    plt.plot(deeltje.r[0], deeltje.r[1], 'o', color=kleuren[k], label=f'deeltje {k}')
    plt.plot([r_begin[0], deeltje.r[0]], [r_begin[1], deeltje.r[1]], '-', color=kleuren[k], lw=0.8)
plt.xlabel('$x$ (m)')
plt.ylabel('$y$ (m)')
plt.title('Begin (open) en eind (dicht) van 10 deeltjes')
plt.legend(fontsize=7, ncol=2)
plt.show()
```

Onze simulaties worden snel “zwaar”. Er moeten veel berekeningen gedaan worden en dat kost nu eenmaal tijd. Nu is het wel zo dat sommige berekeningen meer tijd kosten dan anderen. Om te kijken of een stukje code geoptimaliseerd kan worden, moeten we een timer maken. Dat kan met onderstaande code:

```python
import time
import numpy as np

start = time.time()

array = np.array([])
N = int(1e5)

for i in range(N):
    array = np.append(array,np.random.rand(1))

eind = time.time()
lengte = eind - start

print("Dit kostte ", lengte, "seconde!")

# Alternatief: in één keer een array van N random getallen maken
start2 = time.perf_counter()       # perf_counter is nauwkeuriger voor hele korte tijden
array2 = np.random.rand(N)
eind2 = time.perf_counter()
lengte2 = eind2 - start2

print("Alternatieve methode kostte ", lengte2, "seconde!")

factor = round(lengte / lengte2)
print("De alternatieve methode is ongeveer", factor, "keer sneller.")
```

Idealiter draaien we de bovenstaande code een aantal keer zodat we een goede schatting hebben van de rekentijd.


```{exercise} Timen
:label: ex-intro-3

Bovenstaande code kan natuurlijk veel sneller, in de functie random.rand() kun je het aantal elementen (N) mee geven. D
Voeg in bovenstaande code-cell de alternatieve methode voor het maken van de array toe en bereken de runtime.
Hoeveel keer korter is de runtime?
```

```{tip}
Met de MyST extentie in jupyterlab kun je gebruik maken van [eval](https://mystmd.org/guide/notebooks-with-markdown#myst-inline-expressions). Hieronder kun je de naam van je variabele invoeren die je hierboven heb gespecificeerd om uit te drukken hoeveel korter de runtime is.
```

```{solution} ex-intro-3
De runtime is {eval}`factor` keer korter. Met `np.append` wordt bij élke stap een compleet nieuwe array gemaakt en gekopieerd; `np.random.rand(N)` maakt de array in één keer (in snelle C-code).
```

```python

```

## Aan de slag met deeltjes
Zoom je heel ver in, dan zie je deeltjes rond vliegen.
Elk met een eigen massa, een eigen snelheid en richting.
De deeltjes botsen onderling, wisselen energie uit.
We zouden op basis van een botsingsmodel van deeltjes iets moeten kunnen leren over thermodynamica.
In de thermodynamica gaat het dan om heel veel deeltjes. Maar laten we beginnen met twee botsende 'deeltjes'.

```{exercise}
:label: ex-deeltjes-1
Bekijk onderstaande video.
```

```{iframe} https://www.youtube.com/embed/HEfHFsfGXjs?si=g37KWYOi0LqmuAkD
```

Je raadt het misschien al... deze simulatie gaan we na bouwen!
Daarbij maken we gebruik van Python classes uit het vorige hoofdstuk en de basics van simulaties geleerd in Q1.
Zorg er dus voor dat je weet hoe dit werkt!
We maken ook gebruik van plotten, en daarbovenop een animatie.
Hoe de animatie precies werkt en hoe je die zelf maakt hoef je niet te weten.
Je zou wel in staat moeten zijn de code te lezen.

In de onderstaande cell maken we de ParticleClass aan, en geven we enkele parameters van onze simulatie op.

```python
# Importeren van libraries
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# Maken van de class
class ParticleClass:
    def __init__(self, m, v, r, R):
        self.m = m                         
        self.v = np.array(v, dtype=float)  
        self.r = np.array(r, dtype=float)  
        self.R = R

    def update_position(self):
        self.r += self.v * dt

# Simulation parameters
dt = 0.1                                                            # tijd stap
num_steps = 500                                                     # aantal te nemen stappen
particle = ParticleClass(m=1.0, v=[5.0, 0], r=[0.0, 0.0], R=1.0)    # het maken van ons deeltje
```

```{note} dt
In bovenstaande `update_position` functie hebben we de tijdstap niet als inputvariabele meegegeven, waarbij we dat in de eerdere module wel hebben gedaan.
In deze module gaan we er vanuit dat de tijdstap altijd hetzelfde is voor alle deeltjes in de simulatie.
Daarom definiëren we de tijdstap als een globale variabele in de simulatie.
```

We hebben nu een deeltje met massa, een snelheid, een begin positie en een straal.
We hebben ook al de stapgrootte bepaald!

We willen de beweging van dat deeltje straks bestuderen en moeten dus een plot maken:

```python
# Creeer een figuur en de assen
fig, ax = plt.subplots()
ax.set_xlim(-10, 10)
ax.set_ylim(-10, 10)
ax.set_aspect('equal')
ax.set_title("Animatie")
ax.set_xlabel("x")
ax.set_ylabel("y")

# Toon het deeltje als een rode stip
dot, = ax.plot([], [], 'ro', markersize=10); # semicolon to suppress output
```

Bij het aanmaken van ons deeltje hebben we het deeltje een beginpositie en snelheid mee gegeven.
Als we dan per tijdstap de positie bepalen en deze laten plotten en die plots achter elkaar plakken, dan krijgen we een animatie van het deeltje.
Met FuncAnimation wordt die animatie voor ons gedaan.

```python
# Initialisieren van de functie voor de animatie
def init():
    dot.set_data([], [])
    return dot,

# Updaten van de functie voor elk frame
def update(frame):
    particle.update_position()
    dot.set_data([particle.r[0]], [particle.r[1]])
    return dot,

# Creeer de animatie
ani = FuncAnimation(fig, update, frames=range(200), init_func=init, blit=True, interval=50)

# Omdat we werken met Jup. Notebooks (en niet een .py file)
from IPython.display import HTML
HTML(ani.to_jshtml())

```

`Frames` in FuncAnimation verwijst naar het totaal aantal frames dat gebruikt wordt.
`Interval` naar de snelheid van de animatie, nl. 50 milliseconden ofwel 20 frames per seconde.

Merk op dat als we de laatste cel opnieuw runnen, het deeltje zich niet in de oorsprong bevindt.
Dat is een 'eigenaardigheid' van Jupyter Notebooks.
Het is nu beter om alle code in één cel te plaatsen (hieronder gedaan voor je), zodat we ervoor zorgen dat het deeltje altijd in de oorsprong begint.


```python
# Simulation parameters
dt = 0.1         # time step
num_steps = 500  # number of time steps
particle = ParticleClass(m=1.0, v=[5.0, 0], r=[0.0, 0.0],R=1.0)  

# Create the figure and axis
fig, ax = plt.subplots()
ax.set_xlim(-10, 10)
ax.set_ylim(-10, 10)
ax.set_aspect('equal')
ax.set_title("Particle Animation")
ax.set_xlabel("x")
ax.set_ylabel("y")

# Create the particle as a red dot
dot, = ax.plot([], [], 'ro', markersize=10)

# Initialization function for animation
def init():
    dot.set_data([], [])
    return dot,

# Update function for each frame
def update(frame):
    particle.update_position()
    dot.set_data([particle.r[0]], [particle.r[1]])
    return dot,

# Create animation
ani = FuncAnimation(fig, update, frames=range(200), init_func=init, blit=True, interval=50)

# For Jupyter notebook:
from IPython.display import HTML
HTML(ani.to_jshtml())

```

Een van de dingen die je kunt opmerken, is dat het deeltje niet in zijn doos blijft.

```{exercise} Doorlopende doos
:label: ex-deeltjesmodel-2
Pas de onderstaande code aan zodat de doos een aaneengesloten doos is; als hij links eruit vliegt, komt hij er rechts in (en vice versa).

Controleer je eigen antwoord door de functie hierboven even te vervangen door deze functie, bekijk het resultaat.
```

```python tags=["NB1_doorlopendedoos"]
# doorlopende doos
def update(frame):
    particle.update_position()
    dot.set_data([particle.r[0]], [particle.r[1]])
    # Verlaat het deeltje de doos (rand op x = ±10), dan komt het aan de andere kant weer binnen
    if np.abs(particle.r[0]) >= 10:
        particle.r[0] = -particle.r[0]
    if np.abs(particle.r[1]) >= 10:
        particle.r[1] = -particle.r[1]
    return dot,         
```

```{exercise} Harde wanden
:label: ex-deeltjesmodel-3
Een tweede optie is dat we een doos hebben met harde wanden. Op het moment dat het deeltje de wand raakt, wordt deze gereflecteerd. Schrijf hieronder de code zodat het deeltje in zijn doos blijft, waarbij de doos harde wanden heeft.

Test wederom je code door de vernieuwde functie hierboven te plakken.
```

```python tags=["NB1_hardewand"]
# harde wanden
def update(frame):
    particle.update_position()
    dot.set_data([particle.r[0]], [particle.r[1]])
    # Raakt het deeltje een wand (|x| > 10), dan keert de snelheidscomponent loodrecht op die wand om.
    # Extra check op de richting: alleen omkeren als het deeltje nog naar buiten beweegt,
    # anders kan het 'blijven plakken' als het twee frames achter elkaar buiten de wand is.
    if particle.r[0] * particle.v[0] > 0 and particle.r[0]**2 > 100:
        particle.v[0] = -particle.v[0]
    if particle.r[1] * particle.v[1] > 0 and particle.r[1]**2 > 100:
        particle.v[1] = -particle.v[1]
    return dot,
```

```{exercise}
:label: ex-deeltjesmodel-4

Verander nu de code zodanig dat de beginsnelheid gegeven wordt door $\vec{v}=5\hat{x} + 3\hat{y}$ en het deeltje botst tegen alle muren.
```

```python
# Simulation parameters
dt = 0.1         # time step
num_steps = 500  # number of time steps

particle = ParticleClass(m=1.0, v=[5.0, 3.0], r=[0.0, 0.0], R=1.0)   # v = 5 x-hat + 3 y-hat

# Create the figure and axis
fig, ax = plt.subplots()
ax.set_xlim(-10, 10)
ax.set_ylim(-10, 10)
ax.set_aspect('equal')
ax.set_title("Particle Animation")
ax.set_xlabel("x")
ax.set_ylabel("y")

# Create the particle as a red dot
dot, = ax.plot([], [], 'ro', markersize=10);

# Initialization function for animation
def init():
    dot.set_data([], [])
    return dot,

# Update function for each frame
def update(frame):
    particle.update_position()
    dot.set_data([particle.r[0]], [particle.r[1]])
    # harde wanden in x- én y-richting
    if particle.r[0] * particle.v[0] > 0 and particle.r[0]**2 > 100:
        particle.v[0] = -particle.v[0]
    if particle.r[1] * particle.v[1] > 0 and particle.r[1]**2 > 100:
        particle.v[1] = -particle.v[1]
    return dot,

# Create animation
ani = FuncAnimation(fig, update, frames=range(200), init_func=init, blit=True, interval=50)

# For Jupyter notebook:
from IPython.display import HTML
HTML(ani.to_jshtml())
```

Laten we teruggaan naar ons deeltje. Er is een functie om de positie bij te werken, hoewel de snelheid hetzelfde lijkt te blijven... kunnen we de snelheid veranderen door (bijvoorbeeld) de versnelling door de zwaartekracht?

````{exercise}
:label: ex-deeltjesmodel-5

Hieronder is de ParticleClass aangepast zodat er gebruik gemaakt kan worden van een versnelling.
Maak de simulatie van het deeltje zodat het zich beweegt in een zwaartekrachtsveld met $a = -9.81\hat{y}$.

```{tip}
De tweede solution kun je van hierboven kopieren natuurlijk!
```
````

```python
# Maken van de class met versnelling
class ParticleClass:
    def __init__(self, m, v, r, R):
        self.m = m                         # mass of the particle
        self.v = np.array(v, dtype=float)  # velocity vector
        self.r = np.array(r, dtype=float)  # position vector
        self.R = R                         # radius of the particle

    def update_position(self):
        self.r += self.v * dt
    
    def update_velocity(self, a):
        self.v += a*dt
```


```python

# Simulation parameters
dt = 0.1         # time step
num_steps = 500  # number of time steps
particle = ParticleClass(m=1.0, v=[5.0, 0], r=[0.0, 0.0],R=1.0)  
a = np.array([0.0, -9.81])   # zwaartekrachtsversnelling (m/s^2), naar beneden
# Create the figure and axis
fig, ax = plt.subplots()
ax.set_xlim(-10, 10)
ax.set_ylim(-10, 10)
ax.set_aspect('equal')
ax.set_title("Particle Animation")
ax.set_xlabel("x")
ax.set_ylabel("y")

# Create the particle as a red dot
dot, = ax.plot([], [], 'ro', markersize=10);

# Initialization function for animation
def init():
    dot.set_data([], [])
    return dot,

# Update function for each frame
def update(frame):
    particle.update_velocity(a)
    particle.update_position()
    
    dot.set_data([particle.r[0]], [particle.r[1]])
    # harde wanden, zodat het deeltje in de doos blijft stuiteren
    if particle.r[0] * particle.v[0] > 0 and particle.r[0]**2 > 100:
        particle.v[0] = -particle.v[0]
    if particle.r[1] * particle.v[1] > 0 and particle.r[1]**2 > 100:
        particle.v[1] = -particle.v[1]
    return dot,

# Create animation
ani = FuncAnimation(fig, update, frames=range(200), init_func=init, blit=True, interval=50)

# For Jupyter notebook:
from IPython.display import HTML
HTML(ani.to_jshtml())

```

```{exercise}
:label: ex-deeltjesmodel-6

Wat valt je op aan het behoud van energie?!
Herinner wat we in Q1 hebben gedaan bij de basics van een numerieke simulatie...
```

```{solution} ex-deeltjesmodel-6
De energie is **niet** behouden: de stuiterhoogte verandert per stuiter (in deze volgorde van `update_velocity` en `update_position` neemt de energie langzaam af, in de omgekeerde volgorde neemt hij toe). Natuurkundig zou de som van kinetische en zwaarte-energie, $\tfrac12 m v^2 + m g h$, constant moeten blijven bij een elastische botsing met de wand.

De oorzaak zit in de methode (Euler, zoals in Q1): binnen één tijdstap $\Delta t$ wordt de snelheid constant gehouden, terwijl die door de zwaartekracht verandert. Daarnaast wordt een botsing met de wand pas gezien als het deeltje al een stukje *door* de wand is geschoten. Elke stap ontstaat zo een kleine fout die zich opstapelt. Een kleinere $\Delta t$ maakt de fout kleiner (maar kost meer rekentijd); een betere update-formule (zoals hieronder met $\tfrac12 a \Delta t^2$) helpt ook.
```

Een optie om de simulatie te verbeteren is de tijdstap $\Delta t$ kleiner te maken, maar dan hebben we ook meer geduld meer nodig - het aantal berekeningen schaalt met $\frac{1}{\Delta t}$. Een tweede optie is een meer directe oplossing: We weten dat $a = \mathrm{const.}$ en daarom weten we ook de bewegingsvergelijking van het deeltje!

We willen ook graag weten waar het deeltje is geweest, dat is in onderstaande code toegevoegd.

```python
# Maken van de class met versnelling
class ParticleClass:
    def __init__(self, m, v, r, R):
        self.m = m                  
        self.v = np.array(v, dtype=float)  
        self.r = np.array(r, dtype=float)  
        self.R = R  

    def update_position(self):
        self.r += self.v * dt + 1/2 * a * dt**2  
    
    def update_velocity(self, a):
        """Update the particle's velocity."""
        self.v += a*dt

# Simulation parameters
dt = 0.1         
num_steps = 500  
particle = ParticleClass(m=1.0, v=[0, 0], r=[0.0, 0.0],R=1.0)  
a = np.array([0.0, -5.0])  

track_x = []
track_y = []

# creeeren van de plot en de assen
fig, ax = plt.subplots()
ax.set_xlim(-10, 10)
ax.set_ylim(-10, 10)
ax.set_aspect('equal')
ax.set_title("Particle Animation")
ax.set_xlabel("x")
ax.set_ylabel("y")
track_line, = ax.plot([], [], 'r--', linewidth=1)  

# creeeren van ons rode deeltje
dot, = ax.plot([], [], 'ro', markersize=10);

# initializeren van onze functie voor de animatie
def init():
    dot.set_data([], [])
    return dot,

# Update function for each frame
def update(frame):
    particle.update_position()
    particle.update_velocity(a)

    track_x.append(particle.r[0])
    track_y.append(particle.r[1])
    track_line.set_data(track_x, track_y)
    
    dot.set_data([particle.r[0]], [particle.r[1]])
    if particle.r[0]**2>100: # Check if particle is outside the bounds, np.abs could be used but is slower
        particle.v[0] = -particle.v[0]
    if particle.r[1]**2>100: # Check if particle is outside the bounds, np.abs could be used but is slower
        particle.v[1] = -particle.v[1]
    return dot, track_line

# Create animation
ani = FuncAnimation(fig, update, frames=range(200), init_func=init, blit=True, interval=50)

# For Jupyter notebook:
from IPython.display import HTML
HTML(ani.to_jshtml())
```

We hebben steeds slechts gewerkt met een enkel deeltje. Maar om de simulatie uit het filmpje te maken, hebben we twee deeltjes nodig.

```{exercise}
:label: ex-deeltjesmodel-7

Maak de code hieronder voor twee deeltjes die bewegen in een afgesloten doos. Beide deeltjes ondervinden een zwaartekracht. Beide deeltjes starten op hetzelfde punt, zonder beginsnelheid in de verticale richting. Echter, een van de twee deeltjes heeft een initiële horizontale snelheid.
```

```python
# Simulation parameters
dt = 0.1         # time step
num_steps = 500  # number of time steps
particleA = ParticleClass(m=1.0, v=[0, 0], r=[0.0, 0.0],R=1.0)  
particleB = ParticleClass(m=1.0, v=[3.0, 0], r=[0.0, 0.0],R=1.0)   # zelfde startpunt, wél horizontale beginsnelheid
a = np.array([0.0, -5.0])                                          # zwaartekracht voor beide deeltjes

track_x = []
track_y = []

# Create the figure and axis
fig, ax = plt.subplots()
ax.set_xlim(-10, 10)
ax.set_ylim(-10, 10)
ax.set_aspect('equal')
ax.set_title("Particle Animation")
ax.set_xlabel("x")
ax.set_ylabel("y")
track_line, = ax.plot([], [], 'r--', linewidth=1)  

# Create the particle as a red dot
dotA, = ax.plot([], [], 'ro', markersize=10)
dotB, = ax.plot([], [], 'bo', markersize=10)

# Initialization function for animation
def init():
    dotA.set_data([], [])
    dotB.set_data([], [])
    return dotA, dotB, track_line

# Update function for each frame
def update(frame):
    particleA.update_position()
    particleA.update_velocity(a)

    particleB.update_position()
    particleB.update_velocity(a)

    track_x.append(particleA.r[0])
    track_y.append(particleA.r[1])
    track_line.set_data(track_x, track_y)
    
    dotA.set_data([particleA.r[0]], [particleA.r[1]])
    dotB.set_data([particleB.r[0]], [particleB.r[1]])

    # Check if either particle is outside the bounds, np.abs could be used but is slower
    if particleA.r[0]**2>100: 
        particleA.v[0] = -particleA.v[0]
    if particleA.r[1]**2>100: 
        particleA.v[1] = -particleA.v[1]

    if particleB.r[0]**2>100:
        particleB.v[0] = -particleB.v[0]
    if particleB.r[1]**2>100: 
        particleB.v[1] = -particleB.v[1]

    return dotA, dotB, track_line

# Create animation
ani = FuncAnimation(fig, update, frames=range(200), init_func=init, blit=True, interval=50)

# For Jupyter notebook:
from IPython.display import HTML
HTML(ani.to_jshtml())
```

Nu je een beetje weet hoe een numeriek model werkt, hoe je boundaries kunt opgeven, deeltjes kunt laten versnellen etc, gaan we de deeltjes echt laten interacteren. Hierboven bewogen ze immers nog door elkaar heen...

## Botsingen in 1D
```{exercise}
:label: ex-deeltjes_10

1. Gegeven twee particles elk met straal $R$ en posities $r_1$ en $r_2$. Wat is de (wiskundige) voorwaarde voor een botsing?

2. Kijk naar de onderstaande code en schrijf de voorwaarde voor een botsing op (m.a.w. maak de functie `collide_detection(self, other)` werkend).

3. Vul onderstaande code aan waarbij de twee deeltjes van richting veranderen wanneer ze botsen.

4. Automatiseer en maak de code eleganter waar mogelijk. Kijk daarvoor ook terug naar het aanmaken van een particlearray.
```

```{solution} ex-deeltjes_10
1. Twee bolletjes botsen als de afstand tussen hun middelpunten kleiner is dan de som van hun stralen:
$$\|\vec{r}_1 - \vec{r}_2\| < R_1 + R_2 \quad\Leftrightarrow\quad (x_1-x_2)^2 + (y_1-y_2)^2 < (R_1+R_2)^2$$
   (Met het kwadraat hoeven we geen wortel te trekken; dat is sneller.)
2. Zie `collide_detection` hieronder.
3. Bij een elastische botsing van twee *even zware* deeltjes in 1D wisselen de deeltjes van snelheid: daarmee keren ze allebei om én blijven impuls en kinetische energie behouden. We draaien de snelheden alleen om als de deeltjes naar elkaar toe bewegen, anders botsen ze twee frames achter elkaar (ze overlappen dan nog).
4. De wanden worden met één lus voor alle deeltjes afgehandeld.
```

```python tags=["NB1_botsingsvoorwaarde"]
# Define a class for a particle

# Maken van de class met botsing
class ParticleClass:
    def __init__(self, m, v, r, R):
        self.m = m                  
        self.v = np.array(v, dtype=float)  
        self.r = np.array(r, dtype=float)  
        self.R = R 

    def update_position(self):
        self.r += self.v * dt  

    def collide_detection(self, other):
        dx = self.r[0] - other.r[0]     # afstand in x
        dy = self.r[1] - other.r[1]     # afstand in y
        rr = self.R + other.R           # som van de stralen
        return  dx**2+dy**2 < rr**2 
```

```python
# Simulation parameters
dt = 0.1         # time step
num_steps = 200  # number of time steps

particleA = ParticleClass(m=1.0, v=[2.5, 0], r=[-2.0, 0.0],R=0.45)  
particleB = ParticleClass(m=1.0, v=[-1, 0], r=[0.0, 0.0],R=0.45)  

track_x = []
track_y = []


# Creer de plot

fig, ax = plt.subplots()

ax.set_xlim(-10, 10)
ax.set_ylim(-10, 10)
ax.set_aspect('equal')
ax.set_title("Particle Animation")
ax.set_xlabel("x")
ax.set_ylabel("y")
track_line, = ax.plot([], [], 'r--', linewidth=1)  

# Toon het deeltje als een rode stip
dot, = ax.plot([], [], 'ro', markersize=10); # semicolon to suppress output
dotA, = ax.plot([], [], 'ro', markersize=10)
dotB, = ax.plot([], [], 'bo', markersize=10)

# Initaliseren voor de animatie
def init():
    dot.set_data([], [])
    return dot,

# Updaten van de functie per frame
def update(frame):
    particleA.update_position()
    particleB.update_position()

    track_x.append(particleA.r[0])
    track_y.append(particleA.r[1])
    track_line.set_data(track_x, track_y)
    
    dotA.set_data([particleA.r[0]], [particleA.r[1]])
    dotB.set_data([particleB.r[0]], [particleB.r[1]])

    # botsing tussen de deeltjes onderling (alleen als ze naar elkaar toe bewegen)
    naderen = np.dot(particleA.v - particleB.v, particleA.r - particleB.r) < 0
    if particleA.collide_detection(particleB) and naderen:
        # even zware deeltjes, elastisch in 1D: snelheden wisselen
        particleA.v, particleB.v = particleB.v.copy(), particleA.v.copy()

    # botsing met de wand: in één lus voor alle deeltjes
    for p in [particleA, particleB]:
        for k in range(2):          # k = 0: x-richting, k = 1: y-richting
            if p.r[k] * p.v[k] > 0 and p.r[k]**2 > 100:
                p.v[k] = -p.v[k]

    dot.set_data([particleB.r[0]], [particleB.r[1]])

    return dot, track_line

# Creeer animatie
ani = FuncAnimation(fig, update, frames=range(num_steps), init_func=init, blit=True, interval=50)

# Voor Jupyter notebook:
from IPython.display import HTML
HTML(ani.to_jshtml())
```

Terug naar ons vraagstuk... 
we willen een simulatie waarbij een deeltje met een massa $m_1$ en snelheid $v_1$ op een andere stilstaand deeltje met massa $m_2$ botst.
Deeltje twee beweegt naar een muur, botst tegen de muur en beweegt richting deeltje 1 en botst tegen dit deeltje.
Hoe vaak vindt deze botsing plaats als functie van de massa verhouding $\frac{m_1}{m_2}$?

Daarvoor moeten we even terug naar het botsingsmodel zoals geleerd in [*Klassieke Mechanica*.](https://freekpols.github.io/Mechanica/content/classic/collisions)
Bij elastische botsingen is zowel het impulsmoment als de kinetische energie behouden. 

$$
    \sum_i \vec{p}_i^{before} = \sum_i \vec{p}_i^{after}
$$

$$ 
    E_{kin, before} = E_{kin, after} 
$$

Voor een botsing met twee deeltjes levert dit een analytische oplossing:

$$
\begin{align}
\mathbf{v}'_1 &= \mathbf{v}_1-\frac{2 m_2}{m_1+m_2} \ \frac{\langle \mathbf{v}_1-\mathbf{v}_2,\,\mathbf{x}_1-\mathbf{x}_2\rangle}{\|\mathbf{x}_1-\mathbf{x}_2\|^2} \ (\mathbf{x}_1-\mathbf{x}_2),
\\
\mathbf{v}'_2 &= \mathbf{v}_2-\frac{2 m_1}{m_1+m_2} \ \frac{\langle \mathbf{v}_2-\mathbf{v}_1,\,\mathbf{x}_2-\mathbf{x}_1\rangle}{\|\mathbf{x}_2-\mathbf{x}_1\|^2} \ (\mathbf{x}_2-\mathbf{x}_1)
\end{align}
$$

we vragen je natuurlijk niet om deze vergelijking zelf te schrijven in Python, maar die vergelijking operationaliseren we hieronder wel.

```{exercise} Lezen van code
:label: ex-deeltjes-10

Lees onderstaande code, en probeer wijs te worden wat elk deel van de code doet. 
In het volgende hoofdstuk wordt de code net iets anders gestructureerd en uitgebreider uitgelegd.
```

```{exercise} Toevoegen van een counter
:label: ex-deeltjes-11

Als je de code runt, zie je dat het botsingsmodel goed lijkt te werken.
Er is zelfs een counter toegevoegd die het aantal botsingen dat plaats vindt zou moeten weergeven.
Maar in de code wordt de counter nog niet geupdate.

Voeg op de juiste plaats(en) een update van de counter toe (per botsing moet de counter 1 omhoog gezet worden).
```

```{exercise} Controleer
:label: ex-deeltjes-12

Controleer de uitspraak in de video dat $\pi$ in eens opduikt bij de massaverhouding. 

Wat is de beperkende factor in ons script om het aantal botsingen als functie van de massaverhouding te onderzokeen?
```

```{solution} ex-deeltjes-12
Het klopt: het aantal botsingen geeft de cijfers van $\pi$ als de massaverhouding een macht van 100 is. Met de code hieronder (één wand links, kleine $\Delta t$):

| $m_2/m_1$ | aantal botsingen |
|---|---|
| 1 | 3 |
| 100 | 31 |
| 10 000 | 314 |

De beperkende factor is de **tijdstap** (en dus rekentijd): bij grote massaverhoudingen botst het lichte deeltje heel snel achter elkaar tussen de wand en het zware deeltje. Met een te grote $\Delta t$ schieten de deeltjes door elkaar of door de wand heen en worden botsingen gemist of dubbel geteld. Een kleinere $\Delta t$ lost dat op, maar het aantal rekenstappen schaalt met $1/\Delta t$. Daarnaast moet de simulatie lang genoeg lopen (genoeg frames) én mag het zware deeltje niet via de rechterwand terugkomen, anders tel je extra botsingen.
```


```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

class ParticleClass:
    def __init__(self, m, v, r, R):
        self.m = m                  # mass of the particle
        self.v = np.array(v, dtype=float)  # velocity vector
        self.r = np.array(r, dtype=float)  # position vector
        self.R = R                         # radius of the particle

    def update_position(self):
        self.r += self.v * dt 

    def collide_detection(self, other):
        return np.linalg.norm(self.r - other.r) <= (self.R + other.R)

# Simulation parameters
dt = 0.1         # time step
num_steps = 530  # number of time steps
m1 = 1.0
m2 = 1.0

particleA = ParticleClass(m=m1, v=[0, 0], r=[-4.0, 0.0],R=0.45)  
particleB = ParticleClass(m=m2, v=[-1, 0], r=[-2.0, 0.0],R=0.45)  


# Create the figure and axis

fig, ax = plt.subplots()

ax.set_xlim(-10, 10)
ax.set_ylim(-10, 10)
ax.set_aspect('equal')
ax.set_title("Particle Animation")
ax.set_xlabel("x")
ax.set_ylabel("y")
dot, = ax.plot([], [], 'ro', markersize=10); # semicolon to suppress output

counter = 0

# Create the particle as a red dot
dotA, = ax.plot([], [], 'ro', markersize=10)
dotB, = ax.plot([], [], 'bo', markersize=10)

counter_text = ax.text(-9.5, 9, "")

# Initialization function for animation
def init():
    dot.set_data([], [])
    return dot,

# Update function for each frame
def update(frame):
    global counter
    particleA.update_position()
    particleB.update_position()

    dotA.set_data([particleA.r[0]], [particleA.r[1]])
    dotB.set_data([particleB.r[0]], [particleB.r[1]])

    counter_text.set_text(f"Collisions: {counter}")

    #collision detection and response (alleen als de deeltjes naar elkaar toe bewegen)
    if particleA.collide_detection(particleB) and np.dot(particleA.v - particleB.v, particleA.r - particleB.r) < 0:
        vA, vB, mA, mB, rA, rB = particleA.v, particleB.v, particleA.m, particleB.m, particleA.r, particleB.r
        vA_new = vA - 2 * mB / (mA + mB) * np.dot(vA - vB, rA - rB) / (1e-12+np.linalg.norm(rA - rB))**2 * (rA - rB)
        vB_new = vB - 2 * mA / (mA + mB) * np.dot(vB - vA, rB - rA) / (1e-12+np.linalg.norm(rB - rA))**2 * (rB - rA)
        particleA.v = vA_new
        particleB.v = vB_new
        counter += 1                       # botsing tussen de deeltjes


    # wall collision detection and response
    if particleA.r[0]**2>100 and particleA.r[0]*particleA.v[0] > 0: # alleen als A naar buiten beweegt (anders telt één botsing dubbel)
        particleA.v[0] = -particleA.v[0]
        counter += 1                       # botsing van A met de wand
    if particleA.r[1]**2>100 and particleA.r[1]*particleA.v[1] > 0: 
        particleA.v[1] = -particleA.v[1]
        counter += 1

    dot.set_data([particleB.r[0]], [particleB.r[1]])
    if particleB.r[0]**2>100: 
        particleB.v[0] = -particleB.v[0]

    if particleB.r[1]**2>100: 
        particleB.v[1] = -particleB.v[1]

    return dot, counter_text

# Create animation
ani = FuncAnimation(fig, update, frames=range(200), init_func=init, blit=True, interval=50)

# For Jupyter notebook:
from IPython.display import HTML
HTML(ani.to_jshtml())
```

```{exercise}
Pas de bovenstaande code aan zodat $m_1 = 1$ en $m_2 = 50$. Run de code en geef hieronder als integer aan hoeveel botsingen totaal hebben plaats gevonden. Let op! Het kan zijn dat je voor het precies antwoord nog wat dingen moet aanpassen...
```


```python tags=["NB1_eindantwoord"]
# Zelfde botsingsmodel, maar zonder animatie (veel sneller) en met de aanpassingen die nodig zijn
# voor het juiste antwoord:
#  - alleen een wand links (x = -10): het zware deeltje mag weg rijden en niet terugkomen via een rechterwand;
#  - alleen botsen als de deeltjes naar elkaar toe bewegen (geen dubbele telling bij overlap);
#  - genoeg tijdstappen, zodat alle botsingen hebben plaatsgevonden.
import numpy as np

class ParticleClass:
    def __init__(self, m, v, r, R):
        self.m = m
        self.v = np.array(v, dtype=float)
        self.r = np.array(r, dtype=float)
        self.R = R

    def update_position(self):
        self.r += self.v * dt

    def collide_detection(self, other):
        return np.linalg.norm(self.r - other.r) <= (self.R + other.R)

dt = 0.01
num_steps = 20000
m1 = 1.0
m2 = 50.0

particleA = ParticleClass(m=m1, v=[0, 0], r=[-4.0, 0.0], R=0.45)
particleB = ParticleClass(m=m2, v=[-1, 0], r=[-2.0, 0.0], R=0.45)

num_botsingen = 0
for stap in range(num_steps):
    particleA.update_position()
    particleB.update_position()

    vA, vB, mA, mB, rA, rB = particleA.v, particleB.v, particleA.m, particleB.m, particleA.r, particleB.r
    if particleA.collide_detection(particleB) and np.dot(vA - vB, rA - rB) < 0:
        particleA.v = vA - 2 * mB / (mA + mB) * np.dot(vA - vB, rA - rB) / np.linalg.norm(rA - rB)**2 * (rA - rB)
        particleB.v = vB - 2 * mA / (mA + mB) * np.dot(vB - vA, rB - rA) / np.linalg.norm(rB - rA)**2 * (rB - rA)
        num_botsingen += 1

    if particleA.r[0] < -10 and particleA.v[0] < 0:   # botsing van A met de linkerwand
        particleA.v[0] = -particleA.v[0]
        num_botsingen += 1

print("Aantal botsingen voor m2/m1 =", m2/m1, ":", num_botsingen)
```

```{exercise}
Klaar? Bekijk de twee versies, kies de beste en doe een `Pull Request` naar `Main`. Je partner reviewt de code, doet eventueel suggesties. Je partner is ook degene die uiteindelijke  de Pull Request goed keurt.
```
