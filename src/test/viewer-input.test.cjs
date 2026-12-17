const assert = require('node:assert/strict');
const { readFileSync } = require('node:fs');
const { join } = require('node:path');
const { test } = require('node:test');
const { runInNewContext } = require('node:vm');

function startViewer({ webgl = true, compile = true, link = true } = {}) {
    const frames = [];
    let camera;
    let chartDraws = 0;
    const gl = new Proxy({
        getShaderParameter: () => compile,
        getProgramParameter: () => link,
        attachShader: (_, shader) => assert.ok(shader, "cannot attach a missing shader"),
        getUniformLocation: (_, name) => name,
        uniform2f: (name, x, y) => {
            if (name === 'u_mouse') camera = [x, y];
        },
    }, { get: (target, key) => target[key] ?? (() => ({})) });
    const canvas = new EventTarget();
    Object.assign(canvas, { setAttribute: () => {}, getContext: () => webgl ? gl : null, clientWidth: 800, clientHeight: 600 });
    const window = new EventTarget();
    const psi = Object.assign(new EventTarget(), { value: '0' });
    const chart = {
        width: 300,
        height: 150,
        getContext: () => new Proxy({
            fillRect: () => { chartDraws++; },
        }, { get: (target, key) => target[key] ?? (() => {}) }),
    };
    const controls = {
        'webgl-status': { hidden: true },
        'orbit-help': { hidden: true },
        'chart-convergence': chart,
        'webgl-canvas': canvas,
        'slider-psi': psi,
        'slider-slice': Object.assign(new EventTarget(), { value: '0' }),
        'val-psi': {},
        'val-slice': {},
        'select-color': { value: 'curvature' },
        'hud-sigma': {},
    };
    runInNewContext(readFileSync(join(__dirname, '../../web/js/app.js'), 'utf8'), {
        document: { getElementById: (id) => controls[id] ?? null },
        window,
        console,
        alert: () => {},
        requestAnimationFrame: (callback) => frames.push(callback),
    });

    function emit(target, type, props = {}) {
        const event = Object.assign(new Event(type), props);
        target.dispatchEvent(event);
        // Relay the canvas/control events that naturally bubble to window.
        if (target !== window) window.dispatchEvent(event);
    }
    const mouse = { pointerId: 1, isPrimary: true, pointerType: 'mouse' };
    return {
        mouse, canvas, window, psi, emit, controls,
        chartDraws, framesPending: frames.length,
        draw() { frames.shift()(0); return camera; },
        drag() { emit(window, 'pointermove', { ...mouse, clientX: 20, clientY: 0, buttons: 1 }); },
    };
}

test('scrubbing the manifold slider does not rotate the canvas camera', () => {
    const view = startViewer();
    const original = view.draw();
    view.emit(view.psi, 'pointerdown', { ...view.mouse, button: 0, clientX: 0, clientY: 0 });
    view.psi.value = '1';
    view.emit(view.psi, 'input');
    view.drag();
    assert.deepEqual(view.draw(), original);
});

test('only a primary canvas drag rotates, and losing focus cancels it', () => {
    const view = startViewer();
    const original = view.draw();
    view.emit(view.canvas, 'pointerdown', { ...view.mouse, button: 2, clientX: 0, clientY: 0 });
    view.emit(view.window, 'pointermove', { ...view.mouse, clientX: 20, clientY: 0, buttons: 2 });
    assert.deepEqual(view.draw(), original);
    view.emit(view.canvas, 'pointerdown', { ...view.mouse, button: 0, clientX: 0, clientY: 0 });
    view.drag();
    assert.deepEqual(view.draw(), [0.6, 0.2]);
    view.emit(view.window, 'blur');
    view.drag();
    assert.deepEqual(view.draw(), [0.6, 0.2]);
});

test('without WebGL the view explains the fallback and draws the reference chart', () => {
    const view = startViewer({ webgl: false });
    assert.equal(view.controls['webgl-status'].hidden, false);
    assert.equal(view.controls['slider-psi'].disabled, true);
    assert.equal(view.controls['slider-slice'].disabled, true);
    assert.equal(view.controls['select-color'].disabled, true);
    assert.equal(view.chartDraws, 1);
    assert.equal(view.framesPending, 0);
});

test('primary touch rotates horizontally while cancellation and secondary touches do not', () => {
    const view = startViewer();
    assert.deepEqual(view.draw(), [0.5, 0.2]);
    const primaryTouch = { pointerId: 7, isPrimary: true, pointerType: 'touch' };
    const otherTouch = { pointerId: 8, isPrimary: false, pointerType: 'touch' };
    view.emit(view.canvas, 'pointerdown', { ...primaryTouch, button: 0, clientX: 30, clientY: 35 });
    view.emit(view.window, 'pointermove', { ...otherTouch, buttons: 1, clientX: 130, clientY: 100 });
    assert.deepEqual(view.draw(), [0.5, 0.2]);
    view.emit(view.window, 'pointermove', { ...primaryTouch, buttons: 1, clientX: 50, clientY: 40 });
    assert.deepEqual(view.draw(), [0.6, 0.2]);
    view.emit(view.window, 'pointercancel', primaryTouch);
    view.emit(view.window, 'pointermove', { ...primaryTouch, buttons: 1, clientX: 80, clientY: 40 });
    assert.deepEqual(view.draw(), [0.6, 0.2]);
});

test('mouse drag still changes elevation and releasing outside ends it', () => {
    const view = startViewer();
    assert.deepEqual(view.draw(), [0.5, 0.2]);
    view.emit(view.canvas, 'pointerdown', { ...view.mouse, button: 0, clientX: 30, clientY: 30 });
    view.emit(view.window, 'pointermove', { ...view.mouse, buttons: 1, clientX: 30, clientY: 50 });
    assert.deepEqual(view.draw(), [0.5, 0.1]);
    view.emit(view.window, 'pointerup', { ...view.mouse, button: 0 });
    view.emit(view.window, 'pointermove', { ...view.mouse, buttons: 1, clientX: 80, clientY: 50 });
    assert.deepEqual(view.draw(), [0.5, 0.1]);
});

test('keyboard can orbit the surface without hijacking other controls', () => {
    const view = startViewer();
    assert.equal(view.canvas.tabIndex, 0);
    const initial = view.draw();
    view.emit(view.psi, 'keydown', { key: 'ArrowRight' });
    assert.deepEqual(view.draw(), initial);
    for (const key of ['ArrowRight', 'ArrowUp']) {
        const event = Object.assign(new Event('keydown', { cancelable: true }), { key });
        view.canvas.dispatchEvent(event);
        assert.equal(event.defaultPrevented, true);
    }
    assert.ok(view.draw()[0] > initial[0]);
    for (let i = 0; i < 20; i++) view.emit(view.canvas, 'keydown', { key: 'ArrowUp' });
    assert.equal(view.draw()[1], 0.45);
    assert.equal(startViewer({ webgl: false }).canvas.tabIndex, undefined);
});

for (const failingPhase of ['compile', 'link']) {
    test(`WebGL ${failingPhase} failure leaves reference content available`, () => {
        const view = startViewer({ [failingPhase]: false });
        assert.equal(view.controls['webgl-status'].hidden, false);
        assert.match(view.controls['webgl-status'].textContent, /could not start/);
        for (const id of ['slider-psi', 'slider-slice', 'select-color']) {
            assert.equal(view.controls[id].disabled, true);
        }
        assert.equal(view.chartDraws, 1);
        assert.equal(view.framesPending, 0);
    });
}
