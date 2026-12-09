# Follow a simulation one step at a time

Load **File > Load Template > Algorithms > grover**. The two search wires represent four possible answers. Follow the row `11` in **Results > Joint state** as the circuit marks it and then amplifies it.

1. Click **Spread** (step 1). The `11` row has amplitude `+0.5` and probability `0.25`, just like the other three rows.
2. Click **Oracle** (step 2). Its amplitude is now `−0.5`. Squaring the magnitude still gives `p=0.2500`. This is where the circuit marks its answer.
3. Click **Amplify 11** (step 6). The intervening gates make the marked row add constructively and the others cancel. Only `11` remains, with probability 1.

Click column **2** again to revisit the marked state. **Next step** advances one column, **Play** advances one every two seconds, and **Run ▶** shows the final step.

A wide circuit can finish surprisingly quickly when its gates leave a pattern Quantsim can track. Open **Est. simulation RAM** beside **Run ▶** to see the workspace and readout estimate for the route Full Run plans to use. A phase index keeps gate phases and computes the amplitudes you view. A grouped state can need a larger array when a gate joins two groups. Rerunning can also raise the estimate because the previous result stays in memory until the new one is ready.

Use **Warn above** to flag a large Full Run. To explore a circuit with a fixed workspace per group, enable **Budgeted walkthrough**. A **?** marks a result the editor could not determine at that budget.
