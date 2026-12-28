# Demo: one wheel on a spring and damper, moved by the road

*`DemoScripts/script_demo_VD_wheelOnSpring.m` (menu: "One wheel on a spring and damper, moved up and down by the road"); it shows `fcn_VD_suspensionOneWheel` and draws the spring with `fcn_VD_plotSpringPoints` (W178, W180, D318). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The suspension models this leads to are planned in `Documentation_VDClass_SuspensionModels.md`.*

**Status:** 2026-12-27, Sean Brennan (drafted with Claude); waiting for Sean's look (T022).

## Review now
1. T022: does the spring's motion read well at this size, and is the wheel's motion believable?

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_wheelOnSpring
```
To open it at panel 2:
```matlab
demoStartPanel = 2; script_demo_VD_wheelOnSpring
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 2 | The parts at rest: the wheel (the mass), the spring from the road to the wheel's center, and the point where the road acts | The damper is in the motion but is not drawn |
| 2 of 2, 121 steps | The wheel drives along a random road at 10 m/s for 12 s. Above: the side view, moving with the wheel. Below: the changes of road height, wheel height and spring length, all in cm | The spring gets about 6 cm shorter and longer; the two blue marks on the progress bar jump to those moments. On long waves the wheel rides along with the road and the spring hardly changes; on shorter ones the wheel overshoots the road |

![Panel 2 where the spring is shortest: the orange wheel has sunk toward the gray road, the blue spring between them is compressed; below, the curves of road height, wheel height and spring length up to that moment.](../Images/DemoExplanation_WheelOnSpring_shortest.png)

## The idea
Both ends of the spring move: the lower one with the road (`zr`), the upper one with the wheel (`z`). Both heights are measured from rest, so the weight cancels out:

    mass x wheel acceleration = spring rate x (zr - z) + damper rate x (their speeds)

As a student would type it:
```matlab
roadMotion = @(t) deal(0.02*sin(2*pi*t), 0.02*2*pi*cos(2*pi*t));   % the road's height, and its rate of change
[wheelStates, results] = fcn_VD_suspensionOneWheel(roadMotion, (0:0.01:5)', FigNum=1);
springPoints = fcn_VD_plotSpringPoints(results.SpringElongations(100));   % the spring to draw at that moment
```

## Design questions and choices
1. **Why a soft spring?** Sean's choice (Q410): 1.5 Hz, damping ratio 0.45, 20 kg. That gives a spring of 1777 N/m and a damper of 170 N s/m. A real tire is near 200 kN/m (an estimate): on such a road it would change length by a millimeter or less, too little to see.
2. **Why does the wheel's circle dip into the road?** The circle is drawn rigid, and the spring is what gives. Where it dips in, a real tire would be squashed.
3. **Why does the road act at one point only?** Asked for by Sean (D318): the tire's roundness is left out for now.
4. **Why is the road a sum of sine waves?** It is smooth, it never repeats in an obvious way, and its slope is known exactly, which the damper needs. The mix of waves is not fitted to a measured road.

**Left out on purpose:**
- **The damper's drawing** (Sean, D318: later, or not at all).
- **The body above the wheel**, and its own spring: the next model (W155).
- **Lift-off.** The model's road could pull the wheel down, which no road can. On this road it never has to: the road's push stays above 59 N (the weight is 196 N), and a test checks that it stays above 0.

## Try this
- Set `dampingRatio = 0.1;`: the wheel keeps bouncing after each wave. The road would then also have to pull, so the motion is no longer real.
- Set `naturalFrequency = 5;`: the wheel follows the road closely and the spring hardly moves.

## Where it is tested
The model: `script_test_fcn_VD_suspensionOneWheel` (against the textbook's free swing and steady sine response). The road: `script_test_fcn_VD_roadSurfaceRandomHeight`. The spring's points: `script_test_fcn_VD_plotSpringPoints`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20028. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2026-12-27, Claude: first write (W180).
