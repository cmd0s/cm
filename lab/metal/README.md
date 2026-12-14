# Metal na M4 Max · test Millera–Rabina przy podstawie 2

To osobny eksperyment dla nieparzystych liczb od 3 do 2¹⁰²⁴ − 1
(do 309 cyfr). Nie zmienia biblioteki CM, kolejki MPI ani certyfikatów.
Wynik 1 oznacza przejście testu przy podstawie 2. Przechodzi go również
2047 = 23 × 89. Do potwierdzenia pierwszości nadal potrzebny jest dowód.

## Uruchomienie

Na macOS potrzebne są Clang, Foundation, Metal i GMP. Skrypt domyślnie
szuka GMP w `/opt/homebrew/opt/gmp`. Ścieżkę można ustawić przez
`GMP_PREFIX`. Plik wykonywalny powstaje w katalogu tymczasowym.

```sh
lab/metal/run.sh check
lab/metal/run.sh numbers 3 5 9 15 341 2047 32771
lab/metal/run.sh series
lab/metal/run.sh bench 128 4096 7
lab/metal/run.sh --cpu-only check
```

Polecenie `numbers` przyjmuje do 32 liczb dziesiętnych. Parametry `bench`
to liczba bitów (16–1024), liczba kandydatów (1–8192) i liczba powtórzeń
(1–7). Aby ograniczyć koszt pojedynczego wywołania GPU, skrypt wymaga
`bity × liczba_kandydatów × ceil(bity / 16)² ≤ 2²⁷`.

Przy braku urządzenia Metal program zwraca kod 77. Opcja `--cpu-only`
kompiluje wersję C z GMP, również bez Objective-C i Metal. Wtedy wynik
`Metal=SKIP` informuje o pominięciu GPU. Na badanym Macu urządzenie było
widoczne poza piaskownicą.

## Co sprawdzamy

[mr2.h](mr2.h) zawiera wspólny kod C i Metal. Jeden wątek obsługuje
jednego kandydata. Kwadratowanie Montgomery’ego stosuje podstawę 2¹⁶.
Wtedy iloczyn dwóch cyfr, poprzednia cyfra wyniku i przeniesienie mieszczą
się łącznie w 32 bitach. Mnożenie przez podstawę testu zastępuje podwojenie
modulo n. [probe.m](probe.m) niezależnie wyznacza ten sam predykat przy
użyciu `mpz_powm` i kolejnych kwadratów modulo n w GMP. Niezgodność
któregokolwiek wyniku kończy próbę błędem.

14 grudnia 2026 na Apple M4 Max z GMP 6.3.0 polecenie `check` dało
zgodne wyniki w GMP, C i Metal dla 33 163 przypadków. Obejmują wszystkie
32 767 liczb nieparzystych od 3 do 65 535, po 73 przypadki dla szerokości
32, 64, 128, 256 i 512 bitów oraz 31 dla 1024 bitów. Większe zestawy
zawierają liczby sąsiadujące z potęgami dwójki i deterministyczne próbki.
Sprawdzono także siedem jawnych wejść z polecenia `numbers` powyżej.

## Pomiar przepustowości

Jedna lokalna seria `series` na tym samym Macu. Punktem odniesienia
był jeden wątek GMP. Oba warianty przetwarzają ten sam zestaw liczb
o ustalonej długości w każdym powtórzeniu. Generator GMP używa ziarna
20261214 i dla co szesnastej pozycji wykonuje `mpz_nextprime`.
Przepustowość to liczba wszystkich testów podzielona przez sumę czasów
rzeczywistych z powtórzeń. Dla Metal wliczono alokację buforów, pakowanie
z GMP, wysyłkę, oczekiwanie i odczyt. Przygotowanie danych, kompilacja,
rozgrzewka i porównania wyników są poza pomiarem.

| Bity | Kandydaci w partii | Powtórzenia | GMP/s | Metal/s | Metal / GMP |
|---:|---:|---:|---:|---:|---:|
| 128 | 11 | 7 | 320 833 | 20 387 | 0,064× |
| 128 | 512 | 7 | 384 096 | 792 745 | 2,064× |
| 128 | 4096 | 7 | 393 549 | 4 415 152 | 11,219× |
| 256 | 2048 | 7 | 128 281 | 683 383 | 5,327× |
| 512 | 256 | 7 | 34 756 | 30 092 | 0,866× |
| 1024 | 32 | 3 | 6264 | 175 | 0,028× |

Dla 128 bitów wynik wyraźnie zależał od wielkości partii. Dla pozostałych
szerokości zmieniały się oba parametry, więc nie da się z tej tabeli
wyznaczyć samego wpływu długości liczby. Krótkie pomiary mogą się wahać.

**Na razie pozostawiamy prototyp osobno.** W [CM](../../lib/nt.c)
test przy podstawie 2 jest używany od 3000 bitów. Dla mniejszych liczb
CM wywołuje `mpz_probab_prime_p`. Nie sprawdziliśmy rozmiarów rzędu
33 tys. bitów, pracy z 11 procesami obliczeniowymi ani kosztu testowania
nadmiarowych kandydatów po znalezieniu pierwszego trafienia. Powyższych
współczynników nie można przenieść na czas pełnego dowodu.
